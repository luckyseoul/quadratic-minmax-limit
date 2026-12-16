"""Reduce independent continuations to prefix statistics and compare policies.

Use --pack for fresh .bin data and --report for the compact public records.
The original large training tables supply the fixed and linear rules.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
import gzip
import json
from math import comb
from pathlib import Path

import numpy as np

from deletion_game_common import edges, flip, delete

RATES = (1, 4)
ORDERS = (10, *range(15, 33))


def cell(n, r, div):
    return f"n{n}-r{r}-d{div}"


def sizes(n):
    if n <= 18:
        return 8192, 128
    m = 4096 if n <= 22 else 2048 if n <= 24 else 1024 if n == 25 else 512 if n <= 29 else 256
    return m, 64 if n <= 23 else 32 if n <= 26 else 16 if n <= 28 else 8


@lru_cache(None)
def board(root, n):
    if n == 10:
        row = json.loads((root/"exact/distance.json").read_text())["full"]
    else:
        line, = [s for s in (root/"large/bank.txt").read_text().splitlines()
                 if int(s.split()[0]) == n]
        row = list(map(int, line.split()[2:]))
    assert len(row) == n
    return np.asarray(row, np.uint32)


def mask_bits(row, base):
    n = len(base)
    i, j = np.asarray(edges(n)).T
    change = row ^ base
    m = ((change[:, i] >> j) & 1)
    assert np.array_equal(m, (change[:, j] >> i) & 1)
    assert not ((change >> np.arange(n)) & 1).any()
    assert not (change.astype(np.uint64) >> n).any()
    return m


def pack_one(task):
    root, source, dest, n, r, div = task
    key = cell(n, r, div)
    m, k = sizes(n)
    buf = np.fromfile(source/(key+".bin"), dtype=np.uint8).reshape(m, 4*n+k*(n+2))
    before = buf[:, :4*n].copy().view("<u4")
    mask = mask_bits(before, board(root, n))
    data = buf[:, 4*n:].reshape(m, k, n+2)
    f = data[:, :, 0].astype(int)+256*data[:, :, 1].astype(int)
    d = data[:, :, 2:]
    assert np.max(f) <= comb(n, 2) and not ((f-comb(n, 2)) % 2).any()
    assert np.min(f) >= 1 and np.max(d) < n and not ((d.astype(int)-(n-1)) % 2).any()
    assert (d.sum(axis=2) <= 2*f).all()
    # Each half gives unbiased conditional estimates, independent given the prefix.
    halves = d.reshape(m, 2, k//2, n).sum(axis=2)
    sq = (d.astype(np.uint32)**2).sum(axis=(1, 2))
    cap = np.minimum(d, int(np.sqrt(n))).sum(axis=1)
    oracle = d.max(axis=2).sum(axis=1)
    with (dest/(key+".npz")).open("xb") as file:
        np.savez_compressed(file, changes=np.packbits(mask.astype(np.uint8), axis=1),
                            score=f.sum(axis=1).astype(np.uint16),
                            halves=halves.astype(np.uint16), square=sq.astype(np.uint32),
                            hindsight=oracle.astype(np.uint16), capped=cap.astype(np.uint16))
    return key


@lru_cache(None)
def exact_choices(root):
    # Needed only for the independent order-ten control.
    from deletion_game_exact import certificate
    a = tuple(map(int, board(root, 10)))
    with np.load(root/"exact/polynomials_9.npz") as z:
        rows = [tuple(map(int, rep)) for rep in z["reps"]]
        coeff = z["coeff"]
    lookup = {certificate(x): i for i, x in enumerate(rows)}
    loc = []
    for i in range(10):
        b = delete(a, i)
        loc.append([lookup[certificate(x)] for x in [b]+[flip(b, *e) for e in edges(9)]])
    return coeff, np.asarray(loc)


@lru_cache(None)
def prices(root, n, r):
    # Keep integer ticket counts to make every tie deterministic.
    if n == 10:
        from deletion_game_exact import apply_weights
        coeff, loc = exact_choices(root)
        cost = apply_weights(coeff, 1, 64//r)[loc]
        den = (64//r)**36
    else:
        records = gzip.decompress((root/f"large/n{n}-r{r}.train.gz").read_bytes()).splitlines()
        cost = np.array(records[1].split(), dtype=np.int64).reshape(n, 1+comb(n-1, 2))
        den, _, label, *_ = map(int, records[2].split())
        assert label == cost[:, 0].argmin()
    p = np.zeros((n, comb(n, 2)), dtype=cost.dtype)
    for i in range(n):
        columns = [h for h, e in enumerate(edges(n)) if i not in e]
        p[i, columns] = cost[i, 0]-cost[i, 1:]
    baseline = cost[:, 0].max()-cost[:, 0]
    assert np.max(abs(p)) <= 2*den and np.max(baseline) <= (n-1)*den
    return baseline, p, den


def choose(z, label):
    return z[np.arange(len(label)), label]


def linear(mask, base, p, den, r, div):
    # (13), up to an additive term common to every label.
    # For the experiments a=r/(64 div). Remove the positive denominator.
    v = 64*div
    given = mask @ p.T
    val = (v-2*r)*base+v*given-r*p.sum(axis=1)
    label = val.argmax(axis=1)
    strength = ((val.max(axis=1)-val[:, base.argmax()])/((v-2*r)*den)).astype(float)
    return label, strength


def mean(z):
    return round(float(np.mean(z)), 9)


def stat(z):
    return [mean(z), round(float(np.std(z, ddof=1)/np.sqrt(len(z))), 9)]


def pair_stats(M, R):
    """Estimate variance of conditional means across prefixes, and total variance.

    Half means are independent conditional on one prefix. For independent
    prefixes i and j, E[(M_i-M_j)(R_i-R_j)]/2 is the desired covariance.
    """
    return np.sum((M-M.mean(axis=0))*(R-R.mean(axis=0)), axis=0)/(len(M)-1)


def analyze(root, source, n, r, div):
    m, k = sizes(n)
    key = cell(n, r, div)
    with np.load(source/(key+".npz")) as z:
        mask = np.unpackbits(z["changes"], axis=1, count=comb(n, 2)).astype(np.int64)
        full = z["score"].astype(float)/k
        left, right = z["halves"].astype(float).transpose(1, 0, 2)/(k//2)
        cap = z["capped"].astype(float)/k
        second = z["square"].astype(float)/(k*n)
        oracle = z["hindsight"].astype(float)/k
    assert mask.shape == (m, comb(n, 2)) and left.shape == right.shape == (m, n)
    cost, p, den = prices(root, n, r)
    fixed = int(cost.argmax())
    policy, predicted = linear(mask, cost, p, den, r, div)
    both = (left+right)/2
    a, b = left.argmax(axis=1), right.argmax(axis=1)
    # Select on half one and evaluate on half two, then interchange.
    two = (choose(right, a)+choose(left, b))/2
    short = both[:, fixed]
    before = choose(both, policy)
    upper = both.max(axis=1)
    target = 1.5*full/n
    assert np.all(before <= upper) and np.all(upper <= oracle)
    assert np.all(cap <= both)
    # Paired estimates. Each row is one independent prefix.
    stats = dict(fixed=short, early=before, trained=two, upper=upper, hindsight=oracle,
                 target=target, early_gain=before-short, trained_gain=two-short,
                 upper_gain=upper-short, hindsight_gain=oracle-short,
                 early_margin=before-target, trained_margin=two-target,
                 upper_margin=upper-target, fixed_margin=short-target,
                 training_difference=before-two, predicted_gain=predicted,
                 change=(policy != fixed), flips=mask.sum(axis=1),
                 capped_margin=choose(cap, policy)-target)
    old = pair_stats(left, right).mean()
    disagreement = pair_stats(left-left.mean(axis=1, keepdims=True),
                              right-right.mean(axis=1, keepdims=True)).mean()
    total = np.mean(second)-np.mean(left*right)+old
    q, t = F(r, 64), F(r, 64*div)
    tail = (q-t)/(1-2*t)
    lam = (1-2*tail)**2*t*(1-t)/(q*(1-q))
    return dict(prefixes=m, draws=k, fixed=fixed, a=str(t), b=str(tail), correlation=str(lam),
                variance=round(float(total), 9), shared_variance=round(float(old), 9),
                centered_shared_variance=round(float(disagreement), 9),
                statistics={name: stat(value) for name, value in stats.items()})


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("root", type=Path, help="original deletion experiment folder")
    ap.add_argument("source", type=Path)
    ap.add_argument("destination", type=Path)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--pack", action="store_true")
    mode.add_argument("--report", action="store_true")
    ap.add_argument("--first", type=int, default=10)
    ap.add_argument("--last", type=int, default=32)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    cells = [(n, r, div) for n in ORDERS if args.first <= n <= args.last
             for r in RATES for div in (n, 2)]
    assert cells
    if args.pack:
        args.destination.mkdir(exist_ok=False)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            done = list(pool.map(pack_one, [(args.root, args.source, args.destination, *c)
                                            for c in cells]))
        assert done == [cell(*c) for c in cells]
        print("packed", len(done), flush=True)
    else:
        games = {cell(*c): analyze(args.root, args.source, *c) for c in cells}
        with args.destination.open("x") as f:
            f.write(json.dumps(games, sort_keys=True, indent=2)+"\n")
        print("reported", len(games), flush=True)
