"""Verify the result tables and compare another run against the shipped CSVs.

This checker uses only the Python standard library. Run from the package with
    python verify.py
or point to freshly recomputed tables with
    python verify.py reproduced
The data audit and LP certificates are run separately by audit.py.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from math import isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED = {"reports": 21, "horizons": 147, "precision": 21,
            "sensitivity": 69, "subsamples": 39}
MS = [0.1, 1, 10, 1000, 10000, 30000, 300000]
TIMES = ["0.1 ms", "1 ms", "10 ms", "1 s", "10 s", "30 s", "5 min"]
MONTHS = {"08": "Aug", "09": "Sep", "10": "Oct"}
FOCUS = ["IBBD2026"+m for m in MONTHS]


def require(ok, *detail):
    if not ok:
        raise ValueError(detail)


def read(folder, name):
    with (folder / (name + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        require(len(rows) == EXPECTED[name], name, "row count")
        require(len(reader.fieldnames) == len(set(reader.fieldnames)), name, "duplicate header")
        for i, row in enumerate(rows):
            require(None not in row and None not in row.values(), name, i, "column count")
            for k, v in row.items():
                if k in ("report", "file", "subsample") or (k in ("pivot", "binary_pivot") and not v):
                    continue
                require(isfinite(float(v)), name, i, k)
    return rows


def key(name, row):
    if name == "precision":
        return row["file"]
    if name == "reports":
        return row["report"]
    return row["report"], row[dict(horizons="ms", sensitivity="gamma",
                                   subsamples="subsample")[name]]


def compare(folder, reference):
    total = 0
    bitwise = 0
    for name in EXPECTED:
        src, dest = [d / (name + ".csv") for d in (reference, folder)]
        exact = src.read_bytes() == dest.read_bytes()
        bitwise += int(exact)
        base, test = [read(d, name) for d in (reference, folder)]
        require(list(base[0]) == list(test[0]), name, "columns")
        a, b = [{key(name, r): r for r in rows} for rows in (base, test)]
        require(len(a) == len(base) and a.keys() == b.keys(), name, "keys")
        for i, row in a.items():
            for k, v in row.items():
                u = b[i][k]
                if k in ("file", "report", "subsample") or not v or "." not in v:
                    require(v == u, name, i, k, v, u)
                else:
                    require(isclose(float(v), float(u), abs_tol=1e-6, rel_tol=2e-12),
                            name, i, k, v, u)
                total += 1
        digest = hashlib.sha256(dest.read_bytes()).hexdigest()
        print(name + ".csv", "byte-identical" if exact else "within tolerance", digest)
    print("Compared fields", total, "byte-identical tables", bitwise)


def index(folder):
    reports, horizons, precision, sensitivity, subsamples = [
        read(folder, name) for name in EXPECTED]
    rep = {r["report"]: r for r in reports}
    h = {(r["report"], float(r["ms"])): r for r in horizons}
    p = {r["file"].split(".zip")[0].replace(".", ""): r for r in precision}
    g = {(r["report"], float(r["gamma"])): r for r in sensitivity}
    sub = {(r["report"], r["subsample"]): r for r in subsamples}
    require([len(d) for d in (rep, h, p, g, sub)] == list(EXPECTED.values()), "duplicates")
    with (HERE / "sources.csv").open(encoding="utf-8-sig", newline="") as f:
        a = [Path(r["name"]).stem.replace(".", "") for r in csv.DictReader(f)]
        require(len(a) == 21 and set(a) == set(rep) == set(p), "source coverage")
    return rep, h, p, g, sub


def number(r, k):
    return float(r[k])


def checks(data):
    rep, h, p, g, sub = data
    require(sum(int(v["n"]) for v in rep.values()) == 1669259, "market rows")
    require(sum(int(v["positive"]) for v in rep.values()) == 1666338, "positive rows")
    require(sum(int(r["positive_tail"]) for r in rep.values()) == 4789, "tail")
    require(sum(int(r["over_covered"]) for r in rep.values()) == 43654, "covered")
    require(sum(int(r["bad"]) for r in rep.values()) == 646, "spread check")
    eps = 3e-6
    for name, r in rep.items():
        audit = p[name]
        require(r["positive"] == audit["positive"] and r["n"] == audit["market_rows"],
                name, "counts")
        require(audit["quote_fail"] == r["bad"], name, "spread")
        require(audit["strict_lower_fail"] == audit["strict_upper_fail"] == "0",
                name, "strict feasibility")
        require(audit["location_sum_diff"] == audit["both_equal_total"] ==
                (r["positive"] if name in FOCUS else "0"), name, "venue columns")
        require(abs(number(r, "loss")-number(r, "gain")-number(r, "all_short")) < eps,
                name, "dollars")
        mass = report_total = number(r, "shares")
        for ms in MS:
            row = h[name, ms]
            late = number(row, "late")
            require(0 < late <= mass+eps, name, ms, "late")
            require(abs(number(row, "pct_late")-100*late/report_total) < eps, name, ms)
            lo, hi = (number(row, "sharp_"+z) for z in ("lo", "hi"))
            fl, fh = (number(row, "fre_"+z) for z in ("lo", "hi"))
            require(fl-eps <= lo <= hi+eps and hi <= fh+eps, name, ms, "share bounds")
            for side in ("lo", "hi"):
                v = number(row, "outside_late_"+side)
                span = number(row, "excess_"+side)
                require(abs(100*v/late-number(row, "sharp_"+side)) < eps, name, ms)
                require(abs(100*(v-span)/late-number(row, "mix")) < eps, name, ms)
            floor, ceiling = float("inf"), -float("inf")
            for level in ("1", "2", "4", "5", "10"):
                new_low = number(row, "dmin"+level)
                new_high = number(row, "dmax"+level)
                require(new_low <= new_high+eps and new_low <= floor+eps and
                        new_high >= ceiling-eps, name, ms, level, "dollar nesting")
                floor, ceiling = new_low, new_high
            mass = late
        row = h[name, 1000]
        for key in ("mark_lo", "two_lo", "binary_lo", "clock_lo"):
            require(number(row, "sharp_lo")+eps >= number(r, key), name, key)
        require(number(r, "outer_lo") <= number(r, "clock_lo")+eps and
                number(r, "outer_hi") >= number(r, "clock_hi")-eps, name, "clock")
        require(number(r, "outer_mix_lo")-eps <= number(row, "mix") <=
                number(r, "outer_mix_hi")+eps, name, "mix")
        require(number(r, "outer_cash_lo") <= number(r, "clock_cash_lo")+eps and
                number(r, "outer_cash_hi") >= number(r, "clock_cash_hi")-eps, name, "cash")
    for name in FOCUS:
        r, row = rep[name], h[name, 1000]
        require(number(r, "outer_lo") > number(r, "outer_mix_hi") and
                number(r, "outer_cash_lo") > 0, name, "stress test")
        require(number(r, "all_short") < 0 < number(row, "dmin4"), name, "sign")
        require(number(row, "fre_lo") < number(row, "mix") < number(row, "sharp_lo"),
                name, "composition")
        require(number(g[name, 4], "no_means_lo") < 0, name, "without times")
        require(number(r, "binary_pivot") < number(r, "pivot"), name, "crossing")
        require(0 < number(r, "binary_cash_lo") < number(row, "dmin4"), name, "two bins")
        for level in (1, 2, 4, 5, 10):
            for k, suffix in (("lo", "min"), ("hi", "max")):
                require(abs(number(g[name, level], k)-number(row, "d"+suffix+str(level))) < eps,
                        name, level, "gamma")
        levels = sorted(level for firm, level in g if firm == name)
        require(len(levels) == 23, name, "grid")
        for level in levels:
            entry = g[name, level]
            low = number(entry, "lo")
            require(number(entry, "no_means_lo")-eps <= number(entry, "binary_lo") <= low+eps,
                    name, level, "nested floors")
            require(number(entry, "hi")-eps <= number(entry, "binary_hi") <=
                    number(entry, "no_means_hi")+eps, name, level, "nested ceilings")
            require((number(entry, "binary_lo") > 0) == (level < number(r, "binary_pivot")),
                    name, level, "binary pivot")
            require((low > 0) == (level < number(r, "pivot")), name, level, "pivot")
        for pair in (("below20k", "atleast20k"), ("round", "other")):
            for k in ("shares", "late", "min4", "max4", "gross", "surplus"):
                require(isclose(sum(number(sub[name, group], k) for group in pair),
                                number(sub[name, "full"], k), abs_tol=eps, rel_tol=2e-12),
                        name, pair, k)
        require(number(sub[name, "no_tail"], "count") ==
                number(r, "positive")-number(r, "positive_tail"), name, "tail count")
        require(number(sub[name, "covered_reconcile"], "min4") > 0, name, "checks")
        require(0 <= number(sub[name, "cap24h"], "low")-number(row, "sharp_lo") < .001,
                name, "daily cap")
    print("PASS: report coverage, shares, nested bounds, stress tests and split totals.")


def table_rows(data):
    """Rebuild all numeric rows printed in the empirical section."""
    rep, h, _, g, sub = data

    def cell(v, places=2):
        return rf"\({v:.{places}f}\)"

    def row(*v):
        return " & ".join(v) + r" \\"

    def amount(record, k):
        return cell(number(record, k) / 1e6, 3)

    def month(name):
        return MONTHS[name[-2:]]

    scope, strength, cash, stress, groups, horizon = ([] for _ in range(6))
    for name in sorted(rep):
        r = h[name, 1000]
        scope.append(row(name[:4], month(name), cell(number(r, "late")/1e6, 1),
                         *[cell(number(r, k)) for k in ("pct_late", "mix", "sharp_lo",
                                                        "sharp_hi")], amount(r, "dmin4")))
    for name in FOCUS:
        r, t = rep[name], h[name, 1000]
        strength.append(row(month(name), cell(number(r, "pct_out")), cell(number(t, "mix")),
                            cell(number(t, "fre_lo")), cell(number(r, "mark_lo")),
                            cell(number(r, "two_lo")), cell(number(r, "binary_lo")),
                            cell(number(t, "sharp_lo")),
                            cell(number(t, "excess_lo")/1e6)))
        cash.append(row(month(name), amount(r, "all_short"), amount(g[name, 4], "no_means_lo"),
                        amount(r, "binary_cash_lo"), amount(t, "dmin4"), amount(t, "dmax4"),
                        cell(number(r, "binary_pivot"), 3), cell(number(r, "pivot"), 3)))
        stress.append(row(month(name), cell(number(r, "clock_lo")),
                          amount(r, "clock_cash_lo"), cell(number(r, "outer_mix_hi")),
                          cell(number(r, "outer_lo")), cell(number(r, "outer_hi")),
                          amount(r, "outer_cash_lo"), amount(r, "outer_cash_hi")))
    descriptions = [
        ("full", "All cells"),
        ("below20k", r"Below \$20,000"),
        ("atleast20k", r"At least \$20,000"),
        ("round", "Round lot"),
        ("other", "Other lot flags"),
        ("100orders", "At least 100 orders"),
        ("remove20", "Drop top 20 symbols"),
        ("mid5", r"Midpoint at least \$5"),
        ("whole", "Integer margins"),
        ("reconcile", "Spread check"),
        ("covered_reconcile", "Both checks"),
        ("no_tail", "No five-minute tail"),
        ("cap24h", "One-day cap"),
    ]
    for key, label in descriptions:
        v = [sub[name, key] for name in FOCUS]
        groups.append(row(label, *[cell(number(r, "low")-number(r, "mix")) for r in v],
                          *[amount(r, "min4") for r in v]))
    for ms, label in zip(MS, TIMES):
        v = [h[name, ms] for name in FOCUS]
        horizon.append(row(label, *[cell(number(r, "excess_lo")/1000) for r in v],
                           *[cell(number(r, "dmin4")/1000, 0) for r in v]))
    return dict(scope=scope, strength=strength, cash=cash, stress=stress,
                groups=groups, horizon=horizon)


def manuscript(rows, path):
    tex = path.read_text(encoding="utf8")
    count = 0
    for tag, lines in rows.items():
        start = f"% begin {tag}"
        stop = f"% end {tag}"
        require(tex.count(start) == tex.count(stop) == 1, "table markers", tag)
        printed = tex.split(start)[1].split(stop)[0].strip().splitlines()
        require(printed == lines, tag, "printed rows differ from computed rows")
        count += len(lines)
    print("PASS: all", count, "numeric table rows match tables.tex.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, help="an independent result directory")
    parser.add_argument("--reference", type=Path, default=HERE / "results")
    parser.add_argument("--tex", type=Path, default=HERE / "tables.tex")
    parser.add_argument("--print-rows", action="store_true", help="emit the numeric table rows")
    args = parser.parse_args()
    data = index(args.folder or args.reference)
    checks(data)
    if args.folder is not None:
        compare(args.folder, args.reference)
    rows = table_rows(data)
    if args.print_rows:
        for name, lines in rows.items():
            print(f"% begin {name}")
            print(*lines, sep="\n")
            print(f"% end {name}")
    else:
        manuscript(rows, args.tex)


if __name__ == "__main__":
    main()
