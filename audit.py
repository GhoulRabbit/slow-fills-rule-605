"""Independent transport LP checks and a second read of the original Rule 605 tables.

Usage: python audit.py [raw] [--tables results] or python audit.py --synthetic-only
Requires bounds.py, NumPy, SciPy and Python 3.12. No public data are downloaded.
All masses are divisible. Finite time intervals in the LP are closed. With a
positive unbounded time bin the LP checks the closure under the strict-feasibility
condition in the paper. For the data, run the full strict test in precision.py.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import io
from pathlib import Path
import random
import sys
import zipfile

import numpy as np
import scipy
from scipy.optimize import linprog

import bounds

HERE = Path(__file__).resolve().parent
EDGES = np.array([0, 0.1, 1, 10, 1000, 10000, 30000, 300000], dtype=float)
RADIUS = 0.0000005
ATOL, RTOL = 2e-7, 2e-10
SEED = 605142
# Maximise or minimise each class volume. In the last two objectives the
# outside volume and the improvement volume move in opposite directions.
DIRECTIONS = np.array([
    [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0],
    [0, 0, 1], [0, 0, -1], [1, 0, -1], [-1, 0, 1],
    [2, -1, 3], [-4, 1, -2],
], dtype=float)
TALLY = Counter()
MAXERR = Counter()


def check(test, *context):
    if not test:
        raise AssertionError(context)


def close(name, expected, result, tol, context):
    err = np.max(np.abs(np.asarray(expected) - result))
    check(err <= tol, name, context, expected, result, err, tol)
    MAXERR[name] = max(MAXERR[name], err)


def system(b, q, m, left, cap, dt):
    """Build constraints directly in unobserved price-by-time share cells.

    Removing empty columns makes it impossible to use an absent final bucket.
    In a bounded cell a time moment can range from mass * lower endpoint to
    mass * upper endpoint. For an unbounded cell its closed perspective cone
    has no upper moment constraint. Eliminating each price row's moment
    variables leaves at most two inequalities, independent of the split k.
    """
    cols = np.flatnonzero(b)
    n = len(cols)
    row = np.kron(np.eye(3), np.ones(n))
    col = np.tile(np.eye(n), (1, 3))
    eq = np.vstack((row, col[:-1]))
    rhs = np.r_[q, b[cols[:-1]]]
    hi = np.r_[left[1:], np.inf if cap is None else cap][cols]
    mat = np.kron(np.eye(3), left[cols])
    lim = q * (m + dt)
    if np.isfinite(hi).all():
        mat = np.vstack((mat, -np.kron(np.eye(3), hi)))
        lim = np.r_[lim, -q * np.maximum(0, m - dt)]
    return cols, eq, rhs, mat, lim



class ExactTransport:
    """Check empirical LP optima by a second, integer-arithmetic simplex.

    A volume unit is a millionth of a share. A time unit is half a millionth
    of a millisecond. We store a common positive denominator and an integer
    tableau. All pivots, ratio tests, reduced costs and joint-corner comparisons
    below are exact. Floating point returns only after checking primal and dual
    feasibility. This small implementation serves as an audit of these LPs.
    """

    def __init__(self, b, q, m):
        def micros(v):
            # The original fields use at most six places. The bound below
            # keeps the error in parsing and rescaling below half a unit.
            check(0 <= v < 1_000_000_000, "micro-unit conversion", v)
            return int(round(float(v) * 1_000_000))

        b, q, m = [[micros(v) for v in vals] for vals in (b, q, m)]
        check(sum(b) == sum(q), "integer mass")
        cols = self.cols = [j for j in range(8) if b[j]]
        n = len(cols)
        t = [0, 200000, 2000000, 20000000, 2000000000, 20000000000,
             60000000000, 600000000000]
        # Keep every time column and two of the three class equalities.
        rows, rhs = [], []
        for j in cols:
            rows.append([int(j == k) for k in cols] * 3)
            rhs.append(b[j])
        for i in (0, 1):
            rows.append([int(i == j) for j in range(3) for _ in cols])
            rhs.append(q[i])
        # A nonnegative slack turns each moment inequality into an equality.
        for i in range(3):
            low = [int(i == j)*t[k] for j in range(3) for k in cols]
            rows.append(low)
            rhs.append((2*m[i]+1)*q[i])
            if not b[-1]:
                high = [int(i == j)*t[k+1] for j in range(3) for k in cols]
                rows.append([-a for a in high])
                rhs.append(-max(0, 2*m[i]-1)*q[i])
        r, ns = len(rows), len(rows)-n-2
        self.size = 3*n+ns
        self.den = 1
        self.base = list(range(self.size, self.size+r))
        self.tab = []
        for i, (row, target) in enumerate(zip(rows, rhs)):
            slack = [int(i == j+n+2) for j in range(ns)]
            sign = 1 if target >= 0 else -1
            artificial = [int(i == j) for j in range(r)]
            self.tab.append([sign*x for x in row+slack] + artificial + [abs(target)])
        self.original = [v[:self.size] + [v[-1]] for v in self.tab]
        # Phase I, with one artificial variable per row.
        self.solve([0]*self.size + [1]*r)
        for i, j in enumerate(self.base):
            if j >= self.size:
                check(self.tab[i][-1] == 0, "infeasible exact LP")
                enter = next(k for k in range(self.size) if self.tab[i][k])
                self.pivot(i, enter)
        # Leave the artificial columns in the tableau as B^{-1}, excluded
        # from all subsequent entering-variable searches.
        check(all(row[-1] >= 0 for row in self.tab), "phase I")
        TALLY["exact_cells"] += 1

    def pivot(self, leave, enter):
        pivot = self.tab[leave]
        d = pivot[enter]
        # Fraction-free Gauss-Jordan updates. The old pivot divides every
        # numerator by the determinant identity for a change of basis.
        for i, row in enumerate(self.tab):
            if i != leave:
                a = row[enter]
                self.tab[i] = [(x*d - a*y)//self.den for x, y in zip(row, pivot)]
        self.den = abs(d)
        if d < 0:
            self.tab = [[-x for x in row] for row in self.tab]
        self.base[leave] = enter
        TALLY["exact_pivots"] += 1

    def solve(self, cost):
        for _ in range(10000):
            # Bland's rule on both sides avoids cycling on the degenerate faces.
            weights = [(cost[j], row) for j, row in zip(self.base, self.tab) if cost[j]]
            enter = next((k for k, value in enumerate(cost)
                          if self.den*value < sum(a*x[k] for a, x in weights)), None)
            if enter is None:
                check(all(row[-1] >= 0 for row in self.tab), "primal infeasibility")
                return
            leave = None
            for i, row in enumerate(self.tab):
                if row[enter] <= 0:
                    continue
                if leave is None:
                    leave = i
                    continue
                old = self.tab[leave]
                delta = row[-1]*old[enter] - old[-1]*row[enter]
                if delta < 0 or (delta == 0 and self.base[i] < self.base[leave]):
                    leave = i
            check(leave is not None, "unbounded exact LP")
            self.pivot(leave, enter)
        raise RuntimeError("Exact simplex exceeded pivot limit")

    def certificate(self, cost):
        # Verify the optimum against the original integer matrix, separately
        # from the pivot code. Both witnesses have denominator self.den.
        x = [(j, row[-1]) for j, row in zip(self.base, self.tab)]
        d = self.den
        for row in self.original:
            check(sum(row[j]*v for j, v in x) == row[-1]*d, "exact primal")
        y = [sum(cost[j]*row[k] for j, row in zip(self.base, self.tab))
             for k in range(self.size, self.size+len(self.tab))]
        for j, c in enumerate(cost):
            check(sum(v*row[j] for v, row in zip(y, self.original)) <= c*d, "exact dual")
        check(sum(cost[j]*v for j, v in x) == sum(v*row[-1] for v, row in
              zip(y, self.original)), "duality gap")
        TALLY["exact_certificates"] += 1

    def optima(self, k):
        n = len(self.cols)
        objectives = []
        for direction in DIRECTIONS.astype(int).tolist():
            cost = [weight*int(j >= k) for weight in direction for j in self.cols]
            cost.extend([0]*(self.size-3*n))
            self.solve(cost)
            self.certificate(cost)
            y = [0]*3
            for j, row in zip(self.base, self.tab):
                if j < 3*n and self.cols[j % n] >= k:
                    y[j//n] += row[-1]
            objectives.append((y, self.den))
            TALLY["exact_LPs"] += 1
        for target, improved, outside in ((6, 0, 5), (7, 1, 4)):
            values, den = objectives[target]
            for other, i in ((improved, 0), (outside, 2)):
                a, d = objectives[other]
                check(values[i]*d == a[i]*den, "exact simultaneous corner", k)
            TALLY["exact_corners"] += 1
        return np.array([[v/(d*1_000_000) for v in y] for y, d in objectives])


def transport(case, context, k, b, q, m, left, cap, dt):
    opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}
    cols, eq, rhs, mat, lim = system(b, q, m, left, cap, dt)
    late = np.kron(np.eye(3), (cols >= k).astype(float))
    tol = ATOL + RTOL * q.sum()
    result = []
    for a in DIRECTIONS:
        res = linprog(a @ late, A_ub=mat, b_ub=lim, A_eq=eq, b_eq=rhs,
                      method="highs-ds", options=opts)
        check(res.success, context, a, res.message)
        TALLY[case + "_LPs"] += 1
        x = res.x.reshape(3, -1)
        close("solver_mass", x.sum(0), b[cols], tol, context)
        close("solver_mass", x.sum(1), q, tol, context)
        check(x.min() >= -tol, context, x.min())
        # Convert a moment residual into shares at that row's largest unit cost.
        den = np.maximum(1, np.amax(np.abs(mat), axis=1))
        check(((mat @ res.x - lim) / den).max() <= tol, context, "moment")
        result.append(late @ res.x)
    return np.asarray(result)


def audit_cut(case, label, k, b, q, m, left, cap=None, dt=RADIUS, price=(0.01, 0.02), exact=None):
    context = (label, k, cap, dt)
    b, q, m = (np.asarray(v, dtype=float) for v in (b, q, m))
    check(np.all(q >= 0) and np.all(b >= 0) and q.sum() > 0, context)
    tol = ATOL + RTOL * q.sum()
    close("mass", b.sum(), q.sum(), tol, context)
    # Compute all benchmark optima before calling the formula under test.
    points = transport(case, context, k, b, q, m, left, cap, dt)
    if exact is not None:
        benchmark = exact.optima(k)
        values = np.sum(DIRECTIONS * (points - benchmark), axis=1)
        close('solver_objective', 0., values, tol * 6, context)
        points = benchmark
        tol = 2e-8 + 2e-14 * q.sum()
    lo = np.array([points[2*i, i] for i in range(3)])
    hi = np.array([points[2*i+1, i] for i in range(3)])
    bot, top = bounds.joint(k, b[None], q[None], m[None], lower=left, cap=cap, dt=dt)
    close("marginal", lo, bot[0], tol, context)
    close("marginal", hi, top[0], tol, context)
    for pt, pair in zip(points[6:8], ([lo[0], hi[2]], [hi[0], lo[2]])):
        close("corner", pt[[0, 2]], pair, tol, context)
        close("corner", pt[1], sum(b[k:]) - sum(pair), 2*tol, context)
        TALLY[case + "_corners"] += 1
    for direction, pt in zip(DIRECTIONS[-2:], points[-2:]):
        # The cost-minimizing point on a box cut by a total fills its
        # cheapest coordinate first. Both costs have a unique ordering.
        y = bot[0].copy()
        for i in direction.argsort():
            y[i] += min(top[0, i] - y[i], max(0, sum(b[k:]) - y.sum()))
        close("oblique", pt, y, 3*tol, context)
    # Late unit costs and early unit costs exhaust the reported class dollars.
    # Choose their ratio at the relevant end of [1/g, g], then solve for
    # their level using each LP witness. Handle missing classes explicitly.
    for g in (1.0, 1.5, 4.0, 10.0):
        low, high = bounds.money(q[None], np.array([price]), bot, top, g)
        for pt, ratios, value in ((points[6], (1/g, g), high[0]),
                                  (points[7], (g, 1/g), low[0])):
            cash = 0.0
            for i, amt, ratio, sign in zip((0, 2), price, ratios, (-1, 1)):
                if q[i] > 0:
                    y = np.clip(pt[i], 0, q[i])
                    early_unit = q[i] * amt / (q[i] - y + ratio*y)
                    cash += sign * y * ratio * early_unit
            close("cash", cash, value, tol * max(1, g*sum(price)), context)
            TALLY[case + "_cash"] += 1
    TALLY[case + "_cuts"] += 1


def synthetic():
    for bad_cap in (0.5, 1., np.inf, np.nan):
        try:
            bounds.joint(1, np.array([[1., 1.]]), np.array([[1., 0., 1.]]),
                         np.array([[0.5, 0., 1.]]), lower=[0., 1.], cap=bad_cap, dt=0.)
        except ValueError:
            TALLY["invalid_caps_rejected"] += 1
        else:
            raise AssertionError("The last interval must have positive finite width")
    left = np.array([0., 1., 2., 4.])
    # Singleton, vanishing prices, empty columns, endpoint ties, all early,
    # all late and boundary totals. The last test has no positive tail.
    fixed = [
        ([0, 3, 0, 0], [0, 3, 0], [0, 1, 0], 8.),
        ([1, 0, 2, 0], [1, 0, 2], [1, 0, 4], 8.),
        ([1, 0, 0, 1], [1, 0, 1], [0, 0, 8], 8.),
        ([0, 0, 0, 9], [2, 4, 3], [4, 7, 6], 8.),
        ([2, 1, 1, 1], [1, 2, 2], [2, 0, 3], 8.),
        ([2, 0, 2, 0], [1, 1, 2], [0, 1, 3], None),
    ]
    for j, (b, q, m, cap) in enumerate(fixed):
        for k in range(1, 4):
            audit_cut("boundary", f"fixed{j}", k, b, q, m, left, cap, 0.)
    # An unbounded warm-up: y_0 = 0 is an infimum. Since its mean exceeds
    # one, class 0 needs positive late mass, however small. With a cap H
    # the exact lower bound is 0.5/(H-1), tending to zero.
    for cap in (2., 8., 32., 1024., None):
        l = np.array([0., 1.])
        b, q, m = np.array([2., 1.]), np.ones(3), np.full(3, 1.5)
        if cap == 2.:
            # No feasible completion at this cap, test rejection explicitly.
            try:
                bounds.joint(1, b[None], q[None], m[None], lower=l, cap=cap, dt=0.)
            except ValueError:
                TALLY["rejected"] += 1
            else:
                raise AssertionError("Infeasible mean system accepted")
            continue
        audit_cut("boundary", "unbounded", 1, b, q, m, l, cap, 0.)
        low, _ = bounds.joint(1, b[None], q[None], m[None], lower=l, cap=cap, dt=0.)
        close("limit", 0. if cap is None else 0.5/(cap-1), low, ATOL, "limit")
    rng = np.random.default_rng(SEED)
    for j in range(60):
        h = 2 + j % 7
        l = np.r_[0., np.cumsum(rng.uniform(0.2, 3., h-1))]
        upper = np.r_[l[1:], l[-1] + 4.]
        cap = upper[-1] if j % 3 else None
        cells = rng.integers(1, 51, size=(3, h)).astype(float)
        if j % 5 == 0:
            cells[j % 3] = 0.
        if j % 6 == 0:
            cells[:, -1] = 0.
        if j % 4 == 0:
            cells /= 7.
        times = rng.uniform(l + 0.01, upper - 0.01, cells.shape)
        q, b = cells.sum(1), cells.sum(0)
        m = (times * cells).sum(1) / np.maximum(q, 1.e-15)
        dt = (0., RADIUS, 0.05)[(j // 3) % 3]
        for k in range(1, h):
            audit_cut("random", f"random{j}", k, b, q, m, l, cap, dt)
            # A count-uncertainty envelope need only contain every true
            # allocation. Here the latent ledger is known by construction.
            dq = 0.03
            obs_q = q + rng.uniform(-dq, dq, 3) * (q > 0)
            obs_b = np.maximum(0., b + rng.uniform(-dq, dq, h))
            obs_m = np.maximum(0., m + rng.uniform(-dt, dt, 3))
            lo, hi = bounds.joint(k, obs_b[None], obs_q[None], obs_m[None],
                                  lower=l, cap=cap, dt=dt, dq=dq)
            y = cells[:, k:].sum(1)
            check(np.all(lo <= y + ATOL) and np.all(hi >= y - ATOL), "outer", j, k)
            TALLY["outer"] += 1


TIME = ["CvrdOrderQty" + x for x in (
    "to100microsec", "to1millisec", "to10millisec", "to1sec", "to10sec",
    "to30sec", "to5min", "Othr")]
PRICE = ["ExctdPIOrdersQty", "ExctdOrderAtQuotQty", "ExctdOrderOutQuotQty"]
MEAN = ["ExctdPIOrdWghtdAvgTime", "ExctdAtQuotOrdWghtdAvgTime",
        "ExctdOutQuotOrdWghtdAvgTime"]
UNIT = ["ExctdPIOrdWghtdAvgAmtPerShare", "ExctdOutQuotOrdWghtdAvgAmt"]
BASIS = ["CvrdOrderExctdQty", "CvrdOrderExctdAwayQty", "CvrdOrderQty",
         "ExctdOrderAvgQuotSprd", "AvgEffctvSprd"]
IDENTITY = ["RprtEntityCd", "RptDate", "Symbol", "LotSizeFlag", "OrderSize", "OrderType"]


def report(path, source):
    """Read by SEC field name. Independent of extract, precision and study."""
    name = path.stem.replace(".", "")
    with path.open("rb") as f:
        check(hashlib.file_digest(f, "sha256").hexdigest() == source["sha256"], path.name)
    with zipfile.ZipFile(path) as z:
        files = [v for v in z.namelist() if v.lower().endswith(".txt")]
        check(len(files) == 1, path)
        with z.open(files[0]) as f:
            header = next(f).decode("utf-8-sig").rstrip("\r\n").lower().split("|")
            check(len(header) == len(set(header)) == 55, path.name, "columns")
            ids = [header.index(x.lower()) for x in IDENTITY]
            take = [header.index(x.lower()) for x in TIME + PRICE + MEAN + UNIT + BASIS]
            rows, symbols = [], []
            for raw in f:
                if b"MXXNN" not in raw:
                    continue
                r = raw.rstrip(b"\r\n").split(b"|")
                check(len(r) == len(header), path.name, "malformed")
                if r[ids[-1]] != b"MXXNN":
                    continue
                check((r[ids[0]] + r[ids[1]]).decode() == name, path, "identity")
                symbols.append(b"|".join(r[i] for i in ids[2:5]).decode())
                v = [r[i] for i in take]
                check(all(v[:8]), name, "empty time volume")
                vals = [float(item or 0) for item in v]
                if any(vals[:11]):
                    check(all(v[8:11]), name, "empty price volume")
                    for i, j in ((8, 11), (9, 12), (10, 13), (8, 14), (10, 15)):
                        check(v[j] or not vals[i], name, symbols[-1], j)
                    check(v[-2] and v[-1], name, symbols[-1], "spread")
                rows.append(vals)
    check(len(rows) == len(set(symbols)), name, "keys")
    raw = np.asarray(rows, dtype=float)
    check(np.isfinite(raw).all(), name, "nonfinite")
    check((raw[:, :11] >= 0).all(), name, "negative volume")
    positive = raw[:, :8].sum(1) > 0
    vals = raw[positive]
    b, q, m = vals[:, :8], vals[:, 8:11], vals[:, 11:14]
    amt, base = vals[:, 14:16], vals[:, 16:]
    check(np.all((m >= 0) | (q == 0)), name, "negative active time")
    check(np.all((amt > 0) | (q[:, [0, 2]] == 0)), name, "price")
    t = b.sum(1)
    check(np.max(abs(t - q.sum(1))) < 0.0000005, name, "mass conservation")
    totals = dict(n=len(rows), positive=len(t), shares=t.sum(), outside=q[:, 2].sum(),
                  gain=q[:, 0] @ amt[:, 0], loss=q[:, 2] @ amt[:, 1])
    totals["all_short"] = totals["loss"] - totals["gain"]
    totals["pct_out"] = totals["outside"] * 100 / totals["shares"]
    # Field 12 + field 13 (1-based) is a diagnostic, never an execution weight.
    loc = int((abs(base[:, 0] + base[:, 1] - t) > 0.0000005).sum())
    both = int(((abs(base[:, 0] - t) < 0.0000005) &
                (abs(base[:, 1] - t) < 0.0000005)).sum())
    TALLY["all_market_rows"] += len(rows)
    TALLY["positive"] += len(t)
    TALLY["location_sum_diff"] += loc
    TALLY["both_equal_total"] += both
    TALLY["positive_unbounded_bin"] += int((b[:, -1] > 0).sum())
    TALLY["volume_above_covered"] += int((t - base[:, 2] > 0.0000005).sum())
    return (np.array(symbols)[positive], b, q, m, amt, totals, loc, both)


def samples(name, symbols, b, q):
    """Fixed selection on raw volumes, before consulting the reported bounds."""
    t, late = b.sum(1), b[:, 4:].sum(1)
    frac = (q != np.floor(q)).any(1)
    tail = b[:, -1] > 0
    diverse = (q > 0).all(1)
    split = (late > 0) & (b[:, :4].sum(1) > 0)
    sparse = (q > 0).sum(1) == 1
    rng = random.Random(f"{SEED}-{name}")
    chosen = {int(np.argmax(late)), int(np.argmax(t))}
    for keep in (split & diverse & ~tail, split & diverse & tail, split & frac,
                 sparse, split & ~frac, (t < 1), tail, ~sparse & ~split):
        ix = np.flatnonzero(keep).tolist()
        if ix:
            chosen.add(rng.choice(ix))
    # Sort by symbol for a stable order under a new Python hash seed.
    return sorted(chosen, key=lambda i: symbols[i])


def benchmarks(folder):
    result = []
    for table, key in (("reports", lambda r: r["report"]),
                       ("horizons", lambda r: (r["report"], float(r["ms"])))):
        with (folder / (table + ".csv")).open(encoding="utf-8-sig", newline="") as f:
            data = list(csv.DictReader(f))
        indexed = {key(row): row for row in data}
        check(len(data) == len(indexed) == (21 if table == "reports" else 147), table)
        result.append(indexed)
    return result


def aggregates(name, b, q, totals, tables):
    summary, panel = tables

    def compare(row, key, value):
        # At most 8 displayed decimals in the study-exported tables.
        expected = float(row[key])
        check(np.isclose(value, expected, atol=1e-6, rtol=2e-12),
              name, key, expected, value)
        TALLY["table_checks"] += 1

    for key, value in totals.items():
        compare(summary[name], key, value)
    t = b.sum(1)
    for k in range(1, 8):
        early = b[:, :k].sum(1)
        late = b[:, k:].sum(1)
        w = q[:, 2]
        scale = 100 / late.sum()
        row = panel[name, EDGES[k]]
        compare(row, "late", late.sum())
        compare(row, "pct_late", late.sum() / t.sum() * 100)
        compare(row, "mix", (late * (w / t)).sum() * scale)
        compare(row, "fre_lo", np.maximum(0., w - early).sum() * scale)
        compare(row, "fre_hi", np.minimum(w, late).sum() * scale)


def empirical(rawdir, tables):
    with (HERE / "sources.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    check(len(rows) == len({r["name"] for r in rows}) == 21, "manifest")
    for source in rows:
        path = rawdir / source["name"]
        name = path.stem.replace(".", "")
        ids, b, q, m, amt, totals, loc, both = report(path, source)
        if tables is not None:
            aggregates(name, b, q, totals, tables)
        sub = samples(name, ids, b, q)
        for i in sub:
            exact = ExactTransport(b[i], q[i], m[i])
            for k in range(1, 8):
                audit_cut("real", name + "/" + ids[i], k, b[i], q[i], m[i], EDGES,
                          price=amt[i], exact=exact)
            TALLY["real_cells"] += 1
            TALLY["real_tail_cells"] += int(b[i, -1] > 0)
            TALLY["real_fractional_cells"] += int((q[i] != np.floor(q[i])).any())
        print(f"{name} rows {totals['n']} positive {totals['positive']} "
              f"location-mismatch {loc} both-equal-total {both} LP-cells {len(sub)}",
              flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, nargs="?", default=HERE / "raw")
    parser.add_argument("--tables", type=Path, help="also check reports.csv and horizons.csv")
    parser.add_argument("--synthetic-only", action="store_true")
    args = parser.parse_args()
    if args.synthetic_only and args.tables:
        parser.error("--tables and --synthetic-only are mutually exclusive")
    check(np.array_equal(bounds.L, EDGES) and bounds.EPS == RADIUS, "edges or radius")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}, SciPy {scipy.__version__}")
    print("HiGHS dual simplex, ten objectives per cell-threshold pair, seed", SEED)
    print("HiGHS mass tolerance", ATOL, "+", RTOL, "* cell volume, including solver error")
    print('Exact versus formula tolerance: 2e-8 + 2e-14 * cell volume in shares')
    synthetic()
    print("Synthetic and boundary LPs passed", flush=True)
    if not args.synthetic_only:
        empirical(args.raw, benchmarks(args.tables) if args.tables else None)
    print("Counts")
    for key in sorted(TALLY):
        print(key, TALLY[key])
    print("Maximum absolute discrepancies (shares, except cash in dollars)")
    for key in sorted(MAXERR):
        print(key, format(MAXERR[key], ".9g"))
    print("PASS. LPs check the closed continuous-share model on the selected cells.")
    if not args.synthetic_only:
        print("Integer primal and dual certificates cross-check every empirical LP.")
        print("Empirical opposite-corner identities agree by exact cross multiplication.")
    print("The unbounded-tail interpretation uses the separate strict-feasibility test.")


if __name__ == "__main__":
    main()
