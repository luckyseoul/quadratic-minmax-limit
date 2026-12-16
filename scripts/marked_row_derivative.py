"""Prove the direction of the transfer on the whole interval by ball arithmetic."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
import multiprocessing
import os
from pathlib import Path

import flint
from flint import arb, arb_mat
import numpy as np

from marked_row_minima import RATES, parameters
from marked_row_payoff import read_hist, read_minima


def compress(hist, labels, survivor):
    # Combine cases with the same two oriented best values. Center
    # both by 16 to improve derivative enclosures. For the plain game
    # choose the winning line at right-hand slope, checking both ends.
    grouped = {}
    for j, (p, _, y, f, m, _, w, g) in enumerate(labels):
        if survivor:
            y, f, w, g = p, 0, m, 0
        if (y+f, y) < (w+g, w):
            y, f, w, g = w, g, y, f
        assert y+f >= w+g and 6*y+5*f >= 6*w+5*g
        key = (y, f, w, g)
        if key not in grouped:
            grouped[key] = hist[:, :, j].copy()
        else:
            grouped[key] += hist[:, :, j]
    assert np.array_equal(sum(grouped.values()), hist.sum(axis=2))
    arr = np.column_stack([v.ravel() for v in grouped.values()])
    return list(grouped), arb_mat(arr.tolist())


def weights(n, b, db):
    p, dp = (1-1/b)/2, db/(2*b*b)
    q = 1-p
    # Avoid division by p at the endpoint of the interpolation.
    out = []
    for k in range(n+1):
        mass = p**k*q**(n-k)
        d = k*p**(k-1)*q**(n-k) if k else arb(0)
        if k < n:
            d -= (n-k)*p**k*q**(n-1-k)
        out.append((mass, dp*d))
    return out


def slopes(table, a, da, c, dc, z, dz, prob):
    keys, matrix = table
    law = prob * matrix
    plain = arb(0)
    modified = arb(0)
    for j, (y, f, w, g) in enumerate(keys):
        x, dx = a*y+c*f, da*y+dc*f
        u, du = a*(y-w)/2+c*(f-g)/2, da*(y-w)/2+dc*(f-g)/2
        p, dp = law[0, j], law[1, j]
        base = p*dx+dp*(x-16)
        # Correction E|u+Z|-u for u >= 0. Its u derivative is
        # erf(u/sqrt(2z))-1, and its z derivative is the N(0,z) density.
        density = (-(u*u)/(2*z)).exp()/(2*arb.pi()*z).sqrt()
        r = (u/(2*z).sqrt()).erf()-1
        plain += base
        modified += base+dp*(u*r+2*z*density)+p*(du*r+dz*density)
    return plain, modified


def bound(args):
    den, i, parts = args
    t = arb(2*i+1, 1)/(2*parts)
    b, v = parameters(den)
    a, c = (1+v*(1+t/8)).sqrt(), (1+v*(1-t)).sqrt()
    assert 6*c > 5*a
    da, dc = v/(16*a), -v/(2*c)
    z, dz = v*(45-t*9/2), -v*9/2
    full_w = list(product(weights(36, a, da), weights(9, c, dc)))
    prob = arb_mat([[r*s for (r, _), (s, _) in full_w],
                    [dr*s+r*ds for (r, dr), (s, ds) in full_w]])
    extended, survivor = [slopes(tbl, a, da, c, dc, z, dz, prob) for tbl in TABLES]
    result = {}
    for modified in (False, True):
        h, s = extended[modified], survivor[modified]
        n = MINIMUM[10, den, modified]
        m = MINIMUM[9, den, modified]
        rate = v*n/(20*(1+v))
        values = {
            "extended": h,
            "gain": h-s,
            "field_margin": h-s+rate,
            "credited_margin": h-da*m/b+rate,
            "finite_margin": h-da*m/b+da*(arb(9)/10)**arb("1.5")*n/b,
        }
        # Exclude the extra monotone cost in the original convention.
        for k, val in values.items():
            upper = int((val.upper()*10**6).ceil().fmpz())
            result[("modified_" if modified else "ordinary_")+k] = upper
    return den, i, result


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("counts", type=Path)
    ap.add_argument("minima", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--workers", type=int, required=True)
    args = ap.parse_args()
    assert 1 <= args.workers <= len(os.sched_getaffinity(0))
    flint.ctx.prec = 128
    hist, labels = read_hist(args.counts)
    MINIMUM = read_minima(args.minima)
    TABLES = [compress(hist, labels, s) for s in (False, True)]
    print("tables", [len(k) for k, _ in TABLES], "flint", flint.__version__,
          "workers", args.workers, flush=True)
    entries = {}
    with ProcessPoolExecutor(max_workers=args.workers,
                             mp_context=multiprocessing.get_context("fork")) as pool:
        for den in RATES:
            parts = 64
            pending = list(range(parts))
            layers = []
            maxima = {}
            while pending:
                todo = []
                for d, i, row in pool.map(bound, [(den, i, parts) for i in pending]):
                    assert d == den
                    if max(row.values()) >= 0:
                        todo.extend([2*i, 2*i+1])
                    else:
                        for k, val in row.items():
                            maxima[k] = max(maxima.get(k, val), val)
                layers.append([parts, len(pending), len(todo)//2])
                print(den, layers[-1], flush=True)
                parts *= 2
                pending = todo
                assert not pending or parts <= 8192
            print(den, maxima, flush=True)
            entries[den] = {"subdivision": layers, "upper": maxima}
    with args.out.open("x") as f:
        json.dump({"per": 10**6, "records": entries}, f, indent=2, sort_keys=True)
        f.write("\n")
