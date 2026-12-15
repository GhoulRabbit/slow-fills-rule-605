"""Fetch only the 21 public Rule 605 archives in sources.csv, or recheck a cache.

Python 3.12 standard library. An existing final archive is never overwritten.
Interrupted downloads are staged in NAME.zip.part beside the destination.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import http.client
import os
from pathlib import Path
import re
import time
import urllib.error
import urllib.request
import zipfile


HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "sources.csv"
IB_AUG = "IBBD.202608.zip"
AUG_SPLIT = 18_776_203
BLOCK = 256 * 1024


class Corrupt(ValueError):
    """An archive disagrees with the frozen source manifest."""


class NoRedirect(urllib.request.HTTPRedirectHandler):
    """Do not follow the archived public links to a different resource."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def public_urls():
    result = {}
    for month in ("202608", "202609", "202610"):
        for code in ("CRFN", "FIBS", "HOOD", "IBBD", "JNST", "NFSC", "NITE"):
            dot = "." if code == "IBBD" else ""
            name = f"{code}{dot}{month}.zip"
            if code == "IBBD":
                base = "https://www.interactivebrokers.com/ibbd605Reports/"
            elif code == "JNST":
                base = "https://www.janestreet.com/static/execution-quality-reports/"
            elif code == "NITE":
                ds = "dualstack." if month == "202610" else ""
                base = f"https://virtu-www.s3.{ds}us-east-1.amazonaws.com/uploads/documents/"
            else:
                base = f"https://public.s3.com/rule605/{code.lower()}/"
            result[name] = base + name
    return result


def sources():
    with MANIFEST.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    urls = public_urls()
    if len(rows) != 21 or {v["name"] for v in rows} != set(urls):
        raise Corrupt("Expected the 21 distinct reporting-entity/month archives")
    for row in rows:
        if urls[row["name"]] != row["public_zip"]:
            raise Corrupt(f"Unexpected public link for {row['name']}")
        for field in ("sha256", "txt_sha256"):
            if not re.fullmatch(r"[0-9a-f]{64}", row[field]):
                raise Corrupt(f"Invalid digest in {field}")
        if not 0 < int(row["bytes"]) < 100_000_000:
            raise Corrupt("Unexpected source size")
    return rows


def validate(path, row):
    """Require the archive size, its SHA-256 and the uncompressed report SHA-256."""
    if path.stat().st_size != int(row["bytes"]):
        raise Corrupt(f"{path.name} has the wrong length")
    with path.open("rb") as f:
        zip_hash = hashlib.file_digest(f, "sha256").hexdigest()
    if zip_hash != row["sha256"]:
        raise Corrupt(f"{path.name} ZIP SHA-256 mismatch")
    with zipfile.ZipFile(path) as z:
        members = [v for v in z.infolist() if v.filename.lower().endswith(".txt")]
        if len(members) != 1:
            raise Corrupt(f"{path.name} must contain one text report")
        with z.open(members[0]) as report:
            txt_hash = hashlib.file_digest(report, "sha256").hexdigest()
    if txt_hash != row["txt_sha256"]:
        raise Corrupt(f"{path.name} text SHA-256 mismatch")


def transfer(opener, row, partial, timeout):
    """Append one checked HTTP response. A server ignoring Range must agree on the prefix."""
    n = int(row["bytes"])
    start = partial.stat().st_size if partial.exists() else 0
    if not 0 <= start < n:
        raise Corrupt(f"Invalid partial size for {row['name']}")
    end = n - 1
    headers = {
        "User-Agent": "Public Rule 605 replication",
        "Accept-Encoding": "identity",
    }
    if row["name"] == IB_AUG and start < AUG_SPLIT:
        end = AUG_SPLIT - 1
        headers["Range"] = f"bytes={start}-{end}"
    elif start:
        headers["Range"] = f"bytes={start}-"
    req = urllib.request.Request(row["public_zip"], headers=headers)
    with opener.open(req, timeout=timeout) as response:
        if response.geturl() != row["public_zip"]:
            raise Corrupt("Unexpected redirect")
        if response.headers.get("Content-Encoding", "identity").lower() != "identity":
            raise OSError("Encoded HTTP response cannot be resumed safely")
        if "text/html" in response.headers.get("Content-Type", "").lower():
            raise OSError("Expected the archive, received HTML")
        if response.status == 206:
            field = response.headers.get("Content-Range", "")
            matched = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", field, flags=re.I)
            if not matched:
                raise OSError(f"Missing or invalid Content-Range {field!r}")
            first, last, total = map(int, matched.groups())
            if first != start or not first <= last <= end or total != n:
                raise OSError(f"Unexpected Content-Range {field!r}, requested {start}-{end}")
        elif response.status == 200:
            first, last = 0, n - 1
        else:
            raise OSError(f"Unexpected status {response.status}")
        length = response.headers.get("Content-Length")
        if length is not None and int(length) != last - first + 1:
            raise OSError("Content-Length disagrees with the manifest or byte range")
        # Some mirrors return a full 200 response even to a ranged request.
        # Never append the first bytes of a full response to an existing prefix.
        if first < start:
            with partial.open("rb") as f:
                left = start
                while left:
                    expected = f.read(min(left, BLOCK))
                    if not expected or response.read(len(expected)) != expected:
                        raise Corrupt("Local partial differs from the source prefix")
                    left -= len(expected)
        with partial.open("ab") as f:
            if f.tell() != start:
                raise Corrupt("Partial changed during transfer")
            left = last - start + 1
            while left:
                chunk = response.read(min(left, BLOCK))
                if not chunk:
                    raise OSError("Truncated HTTP response")
                if f.tell() == 0 and chunk[:2] != b"PK":
                    raise OSError("Unexpected response signature")
                f.write(chunk)
                left -= len(chunk)
            f.flush()
            os.fsync(f.fileno())


def acquire(row, directory, *, check_only=False, timeout=90, retries=5):
    path = directory / row["name"]
    partial = path.with_suffix(path.suffix + ".part")
    if path.is_symlink() or partial.is_symlink():
        raise Corrupt(f"Refusing symlink at {path.name} or its staging file")
    if path.exists():
        validate(path, row)
        return "cached"
    if check_only:
        raise FileNotFoundError(path)
    opener = urllib.request.build_opener(NoRedirect())
    directory.mkdir(parents=True, exist_ok=True)
    expected = int(row["bytes"])
    failures = resets = 0
    while True:
        size = partial.stat().st_size if partial.exists() else 0
        try:
            if size >= expected:
                validate(partial, row)
                if path.exists():
                    validate(path, row)
                    return "cached"
                # Atomic create-if-absent on a single filesystem. A verified
                # file that another process already published is never replaced.
                try:
                    os.link(partial, path)
                except FileExistsError:
                    validate(path, row)
                partial.unlink()
                return "fetched"
            transfer(opener, row, partial, timeout)
        except Corrupt:
            # Only the staged download is reset, never an existing final file.
            if resets or not partial.exists() or path.exists():
                raise
            with partial.open("wb"):
                pass
            resets += 1
        except (urllib.error.URLError, TimeoutError, http.client.HTTPException, OSError) as err:
            if failures >= retries:
                raise
            failures += 1
            print(f"{path.name} retry {failures}/{retries}: {err}", flush=True)
            time.sleep(min(16, 2 ** (failures - 1)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", nargs="?", type=Path, default=HERE / "raw")
    ap.add_argument("--check-only", action="store_true", help="verify without network access")
    ap.add_argument("--timeout", type=float, default=90)
    ap.add_argument("--retries", type=int, default=5)
    args = ap.parse_args()
    if args.timeout <= 0 or args.retries < 0:
        ap.error("timeout must be positive and retries nonnegative")
    rows = sources()
    for row in rows:
        label = acquire(row, args.directory, check_only=args.check_only,
                        timeout=args.timeout, retries=args.retries)
        print(f"{row['name']} {label} ZIP and report digests verified", flush=True)
    print("Verified", len(rows), "archives,", sum(int(r["bytes"]) for r in rows), "bytes")


if __name__ == "__main__":
    main()
