"""A two-horizon score. Run after acquisition, with the archive directory as argument."""
from pathlib import Path
from argparse import ArgumentParser
import numpy as np
from acquire import sources, validate
from extract import read
from bounds import joint, money, L, EPS

HERE = Path(__file__).resolve().parent


def penalty(q, means, p, cut, top, G):
    """Savings that must be removed from the sum of individual maximum gains.

    Use only the improved class's time budget, so the resulting bound on the
    joint score is conservative. A dual feasible price of time gives the bound.
    """
    if G <= 1 or not np.all(np.diff(np.r_[0., cut]) > 0):
        raise ValueError("Need G>1 and strictly increasing positive cutoffs")
    steps = np.diff(np.r_[0., cut])
    m = means + EPS
    u = np.divide(top, q[:,None], out=np.zeros_like(top), where=q[:,None] > 0)
    assert (u >= 0).all() and (u <= 1 + 1e-12).all()
    u = np.clip(u, 0., 1.)
    bind = np.sum(u * steps, axis=1) > m
    u, m, dollars = u[bind], m[bind], (q*p)[bind]

    def f(r):
        return G*r / (1+(G-1)*r)

    def opt(lam):
        return np.clip((np.sqrt(G / (lam[:,None]*steps))-1) / (G-1), 0., u)

    lo, hi = np.zeros(len(m)), np.full(len(m), G/steps.min())
    for _ in range(60):
        mid = (lo+hi)*0.5
        above = np.sum(opt(mid)*steps, axis=1) > m
        lo[above] = mid[above]
        hi[~above] = mid[~above]

    r = opt(hi)
    dual = hi*m + np.sum(f(r)-hi[:,None]*steps*r, axis=1)
    primal = np.sum(f(r), axis=1)
    assert (np.sum(r*steps, axis=1) <= m+1e-9).all()
    assert np.allclose(dual, primal, atol=1e-11, rtol=1e-11)
    old = np.sum(f(u), axis=1)
    assert (dual <= old+1e-11).all()
    return np.dot(dollars, np.maximum(0., old-dual))


def calculate(raw):
    yield "report       Gamma   pointwise_sum   correction   joint_floor"
    for row in sources():
        if not row["name"].startswith("IBBD."):
            continue
        path = raw / row['name']
        validate(path, row)
        code, keys, arr = read(path)
        assert path.name == "IBBD." + code[4:] + ".zip"
        arr = arr[arr[:, 8:11].sum(1) > 0]
        b, q, m, price = arr[:,:8], arr[:,8:11], arr[:,11:14], arr[:,21:23]
        kk = [4,5]
        endpoint = [joint(k,b,q,m) for k in kk]
        upper = np.column_stack([hi[:,0] for _, hi in endpoint])
        for G in (4., 4.25, 4.5, 5., 5.1):
            single = sum(money(q,price,lo,hi,G)[0].sum() for lo,hi in endpoint)
            change = penalty(q[:,0],m[:,0],price[:,0],L[kk],upper,G)
            yield f"{code}   {G:5.2f}   {single:13.2f}   {change:10.2f}   {single+change:11.2f}"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    args = ArgumentParser(description=__doc__)
    args.add_argument("raw", type=Path)
    a = args.parse_args()
    # Equal prices of time at an interior optimum. d=(1,4), G=4, dual price=.49.
    w = np.array([1.,4.])
    y = (np.sqrt(4./(.49*w))-1.) / 3.
    test = penalty(np.ones(1), np.array([y@w-EPS]), np.ones(1),
                   np.cumsum(w), np.ones((1,2)), 4.)
    assert abs(test - (2.-np.sum(4*y/(1.+3*y)))) < 1e-12
    out = list(calculate(a.raw))
    assert len(out) == 16
    print(*out, sep="\n")
    ref = HERE / "multicut.txt"
    if ref.exists() and ref.read_text(encoding='utf-8-sig').splitlines() != out:
        raise ValueError("The two-horizon score differs from multicut.txt")
