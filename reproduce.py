"""Run v2 from the two original reports into a new folder and compare every table."""
from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def main():
    if not __debug__ or sys.version_info < (3, 11):
        raise SystemExit("Run Python 3.11 or later with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path, help="directory for the original ZIP files")
    parser.add_argument("run", type=Path, help="new directory for derived tables and tables.tex")
    parser.add_argument("--download", action="store_true", help="fetch absent ZIPs from the reporting broker")
    parser.add_argument("--scipy", action="store_true", help="also run the independent floating-point LP checks")
    args = parser.parse_args()
    raw, run = args.reports.resolve(), args.run.resolve()
    if run.exists() or run == raw or run in raw.parents:
        raise SystemExit("Choose a new output directory separate from the reports.")
    if run.is_relative_to(ROOT / "results") or raw.is_relative_to(ROOT / "results"):
        raise SystemExit("Choose working directories outside the reference results.")
    print(platform.python_implementation(), platform.python_version(), platform.system(), platform.machine(), flush=True)
    if args.scipy:
        import numpy, scipy
        print("NumPy", numpy.__version__, "SciPy", scipy.__version__, flush=True)
    run.mkdir(parents=True)
    out = run / "results"
    env = dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    def execute(name, *params):
        print("\nRunning", name, flush=True)
        subprocess.run([sys.executable, "-B", "-u", ROOT / "code" / (name + ".py"), *params],
                       check=True, env=env)
    execute("sources", raw, *(["--download"] if args.download else []))
    for name in ("study", "subsets", "hierarchy", "common", "score", "strict", "stress", "spread", "ramps"):
        execute(name, raw, out)
    execute("audit", raw, out, *(["--scipy"] if args.scipy else []))
    execute("examples")
    execute("tables", out, run / "tables.tex")
    execute("page", out, run / "index.html")
    def listing(folder):
        return sorted(f.relative_to(folder) for f in (folder / "results").glob("*.csv")) + [Path("tables.tex"), Path("index.html")]
    names = listing(ROOT)
    if listing(run) != names:
        raise SystemExit("Output inventory mismatch.")
    print("\nSHA-256 of reproduced files", flush=True)
    for name in names:
        actual, reference = run / name, ROOT / name
        if actual.read_bytes() != reference.read_bytes():
            raise SystemExit("Reference mismatch in " + str(name))
        print(digest(actual), name.as_posix(), flush=True)
    print(len(names), "files matched byte for byte.", flush=True)

if __name__ == "__main__":
    main()
