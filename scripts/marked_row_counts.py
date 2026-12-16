"""Count distinct flips by location on the marked graph using int64 CUDA."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import time

import cupy as cp
import numpy as np

from deletion_game_exact import shells
from marked_row_graph import load
from marked_row_minima import read

MINIMA = "5c988c5ea10e063f63f5c6c71f7dcda85eb6c953f1a9a6186a5134d4a248f6ee"
STEP = r"""
extern "C" __global__
void step(int n, int k, const int *ptr, const int *row,
          const long long *prev, const long long *cur, long long *out,
          int *bad) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n * 10) return;
    int a = i / 10, b = i % 10;
    long long x = -(37-k) * prev[i];
    for (int s = ptr[a]; s < ptr[a+1]; s++)
        x += cur[10*row[s]+b];
    if (x < 0 || x % (k+1) != 0) atomicExch(bad, 1);
    out[i] = x / (k+1);
}
"""


def histogram_types(data):
    # Store two oriented quadruples. Each has the raw maximum, largest
    # field at a raw winner, and the two pieces at the extended optimum.
    table = data["table"].astype(np.int16)
    fields = np.arange(1, 10, 2, dtype=np.int16)[None, :, None]
    raw = table.max(axis=1)
    assert not ((raw[:, None, :] - table) % 4).any()
    keep = np.where(table == raw[:, None, :], fields, 0).max(axis=1)
    joint = (table+fields).max(axis=1)
    take = np.where(table+fields == joint[:, None, :], table, -100).max(axis=1)
    row = joint-take
    assert ((row >= 1) & (row <= 9)).all()
    # Ratios of survivor to field amplitude from 1 to 7/5 inclusive
    # have a common maximizer. Check both endpoints with integer scores.
    assert np.array_equal((7*table+5*fields).max(axis=1), 7*take+5*row)
    keys = np.stack((raw, keep, take, row), axis=2).reshape(len(raw), 8)
    labels, groups = np.unique(keys, axis=0, return_inverse=True)
    return labels, groups.ravel()


def incoming(adj):
    # Preserve multiplicities, including a loop for each move of that sort.
    n, d = adj.shape
    assert d == 36 and n*d < 2**31 and 10*n < 2**31
    counts = np.bincount(adj.ravel(), minlength=n)
    ptr = np.r_[0, counts.cumsum()].astype(np.int32)
    row = (np.argsort(adj.ravel()) // d).astype(np.int32)
    assert ptr[-1] == n*d and not (counts == 0).any()
    return cp.asarray(ptr), cp.asarray(row)


def count(start, adj, ptr, row, groups, kernel):
    n = len(adj)
    initial = np.zeros(n, dtype=np.int64)
    initial[start] = 1
    star = np.stack(list(shells(initial, adj[:, 36:], transpose=True)), axis=1)
    assert np.array_equal(star.sum(axis=0), [comb(9, j) for j in range(10)])
    labels = cp.asarray(np.argsort(groups).astype(np.int32))
    ends = cp.asarray(np.bincount(groups).cumsum()-1)
    cur = cp.asarray(star, order="C")
    prev = cp.zeros_like(cur)
    other = cp.empty_like(cur)
    bad = cp.zeros(1, dtype=cp.int32)
    bins = []
    for k in range(37):
        # Group rows without a floating point reduction or an atomic scatter.
        cum = cp.cumsum(cur[labels], axis=0, dtype=cp.int64)[ends]
        cum[1:] = cum[1:]-cum[:-1]
        bins.append(cum.T)
        if k < 36:
            kernel(((10*n+255)//256,), (256,),
                   (np.int32(n), np.int32(k), ptr, row, prev, cur, other, bad))
            prev, cur, other = cur, other, prev
    assert not int(bad[0])
    return cp.asnumpy(cp.stack(bins))


def validate(z, labels, full, small):
    p = np.maximum(labels[:, 0], labels[:, 4])
    y = np.maximum(labels[:, 2]+labels[:, 3], labels[:, 6]+labels[:, 7])
    assert z.dtype == np.int64 and not (z < 0).any()
    raw, extended = z@p, z@y
    sums = z.sum(axis=2)
    expected = np.zeros(46, dtype=np.int64)
    for k in range(37):
        for j in range(10):
            assert sums[k, j] == comb(36, k)*comb(9, j)
            assert raw[k, j] == int(small[k])*comb(9, j)
            expected[k+j] += extended[k, j]
    assert np.array_equal(expected, full)
    # Reverse all 45 edges. The score table interchanges orientations.
    where = {tuple(r): i for i, r in enumerate(labels)}
    reverse = [where[tuple(r[4:])+tuple(r[:4])] for r in labels]
    assert np.array_equal(z, z[::-1, ::-1, reverse])


def compute(data, minima, out):
    t0 = time.monotonic()
    starts = {i for row in minima["minima"] if row["n"] == 10 for i in row["indices"]}
    assert starts == {25983}
    high, low = load(10), load(9)
    roots, mult = np.unique(data["ids"][25983], return_counts=True)
    labels, groups = histogram_types(data)
    kernel = cp.RawKernel(STEP, "step")
    ptr, row = incoming(data["adj"][:, :36])
    print("classes", roots.tolist(), "multiplicities", mult.tolist(),
          "types", len(labels), flush=True)
    hist = []
    for start in roots:
        z = count(start, data["adj"], ptr, row, groups, kernel)
        validate(z, labels, high["coeff"][:, 25983],
                 low["coeff"][:, data["small"][start]])
        assert np.array_equal(z, z[:, ::-1])
        hist.append(z)
        print("verified", int(start), np.count_nonzero(z),
              round(time.monotonic()-t0, 3), flush=True)
    with out.open("xb") as f:
        np.savez_compressed(f, labels=labels, roots=roots, mult=mult, hist=np.stack(hist))


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("marked", type=Path)
    ap.add_argument("minima", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    print("numpy", np.__version__, "cupy", cp.__version__,
          cp.cuda.runtime.runtimeGetVersion(), cp.cuda.runtime.getDeviceProperties(0)["name"],
          flush=True)
    assert sha256(args.minima.read_bytes()).hexdigest() == MINIMA
    compute(read(args.marked), json.loads(args.minima.read_text()), args.out)
