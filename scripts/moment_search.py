"""Find per-spin moment certificates. All acceptance tests reside in moment_contact."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import json
import math
import os
import warnings

import numpy as np
from scipy.optimize import linprog, OptimizeWarning

from moment_contact import MASS, UNIT, source, minor, check, hard


def atoms(a):
    """Start each sign at every non-strict Boolean local maximum."""
    n = len(a)
    x = 1. - 2.*((np.arange(1 << (n-1))[:, None] >> np.arange(n)) & 1)
    both = np.concatenate((x, x))
    s = np.repeat([1, -1], len(x))
    g = (both @ a)*s[:, None]
    ok = (g*both).min(axis=1) >= 0
    return both[ok], s[ok]


def law_grid(x, s, w, p):
    """Round the masses first, then meet the p-moment constraints exactly."""
    min_mass = (MASS+p*p-1)//(p*p)
    mplus = max(min_mass, min(MASS-min_mass, round(MASS*float(w[s == 1].sum()))))
    mass = np.zeros(len(s), dtype=np.int64)
    for sign, total in ((1, mplus), (-1, MASS-mplus)):
        ix = np.flatnonzero(s == sign)
        fr = w[ix]*total/w[ix].sum()
        mass[ix] = np.floor(fr).astype(np.int64)
        r = total - int(mass[ix].sum())
        assert 0 <= r <= len(ix)
        if r:
            mass[ix[np.argsort(fr-mass[ix])[-r:]]] += 1
    assert mass.sum() == MASS
    x = x.copy()
    x /= np.maximum(((mass/MASS) @ abs(x)**p)**(1/p), 1e-12)
    xx = np.trunc(x*UNIT).astype(np.int64)
    law = [[int(m), int(sign), v.tolist()] for m, sign, v in zip(mass, s, xx) if m]
    for i in range(x.shape[1]):
        while sum(m*abs(v[i])**p for m, _, v in law) > MASS*UNIT**p:
            for _, _, v in law:
                v[i] -= (v[i] > 0) - (v[i] < 0)
    return law


def search(a, p, iterations=60):
    a = np.array(a, dtype=float)
    n = len(a)
    x0, s0 = atoms(a)
    eps = 1./p**2
    x, s = x0.copy(), s0.copy()
    h = (x * (x @ a)).sum(axis=1)*s/2
    d = np.full(n, 2*max(h)/n)
    best_hi = math.inf
    best_lo = -math.inf
    for num in range(iterations):
        # Generate candidate contacts by coordinate ascent in the dual.
        y = x0.copy()
        for sweep in range(24):
            prev = y.copy()
            for i in range(n):
                field = s0*(y @ a[i])
                y[:, i] = np.sign(field)*(abs(field)/d[i])**(1./(p-1))
            if abs(y-prev).max() < 1e-11:
                break
        score = (y * (y @ a)).sum(axis=1)*s0/2
        raw = score - abs(y)**p @ d / p
        b = [max(raw[s0 == sign]) for sign in (1, -1)]
        hi = max(b) - eps*abs(b[0]-b[1]) + d.sum()/p
        if hi < best_hi:
            prices = np.maximum(1, np.rint(d*UNIT).astype(np.int64)).tolist()
            best_hi = hi
        # Solve the restricted primal with both orientation constraints.
        active = raw >= np.where(s0 == 1, b[0], b[1])-0.05
        x = np.concatenate((x, y[active]))
        s = np.concatenate((s, s0[active]))
        h = np.concatenate((h, score[active]))
        lhs = np.vstack(((abs(x)**p).T, -(s == 1).astype(float), -(s == -1).astype(float)))
        rhs = np.r_[np.ones(n), -eps, -eps]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=OptimizeWarning, message="Unrecognized options.*")
            res = linprog(-h, lhs, rhs, np.ones((1, len(x))), np.array([1.]),
                          method="highs-ds", options={"threads": 1, "presolve": False,
                          "dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9})
        if not res.success:
            if num:
                break
            raise RuntimeError(res.message)
        w = np.maximum(res.x, 0)
        if -res.fun > best_lo:
            keep = w > 0
            law = law_grid(x[keep], s[keep], w[keep], p)
            best_lo = -res.fun
        if best_hi-best_lo <= 1e-8:
            break
        d = np.maximum(-p*res.ineqlin.marginals[:n], 0.08)
    return {"law": law, "prices": prices}


def solve(arg):
    tag, a, p = arg
    proof = search(a, p)
    lo, hi = check(a, p, proof)
    return {"tag": tag, "p": p, "proof": proof, "lo": str(lo), "hi": str(hi)}


def tasks(exponents, full_only=False):
    jobs = {}
    for n, idx, h, a in source():
        assert hard(a) == h
        for p in exponents:
            jobs[f"{n}/{idx}", p] = a
            if not full_only:
                for i in range(n):
                    jobs[f"{n}/{idx}/{i}", p] = minor(a, i)
    # A complete signing on three vertices is unique up to the free symmetries.
    for p in exponents:
        jobs["3/0", p] = [[0,1,1], [1,0,1], [1,1,0]]
    return [(tag, a, p) for (tag, p), a in jobs.items()]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--p", nargs="+", type=int, default=[16, 32, 64])
    args = parser.parse_args()
    assert 1 <= args.workers <= len(os.sched_getaffinity(0))
    jobs = tasks(args.p)
    print(len(jobs), "certificates requested", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("fork")) as pool:
        with args.out.open("x") as f:
            for item in pool.map(solve, jobs, chunksize=1):
                print(json.dumps(item, separators=(",", ":")), file=f, flush=True)
