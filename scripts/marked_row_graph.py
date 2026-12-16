"""Mark the restored row in the stored deletion classes.

The canonical form first switches all incident signs to +1. Permutations
of the remaining vertices are now the only allowed identifications.
Run as a script with numpy and pynauty on a host supporting fork.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from math import comb
import multiprocessing
import os
from pathlib import Path
import time

import numpy as np
import pynauty

from deletion_game_common import delete, edges, flip, spins
from deletion_game_exact import certificate, shells

RECORD = Path("evidence/deletion_game_20261215/exact")
DIGEST = {
    9: "7322f4148bbc84f7361d69dc04b49bf6d82bf9e7799c919731fcc77771ec2a8c",
    10: "549b1cc4fb2d6c6722fe01e5d5646e0a0799652ce079b42a28dfb585204b237b",
}
INDEX = {}
NEIGHBORS = ()


def load(n):
    path = RECORD / f"polynomials_{n}.npz"
    assert sha256(path.read_bytes()).hexdigest() == DIGEST[n]
    with np.load(path) as f:
        return dict(f)


def switch(a, z):
    mask = (1 << len(a))-1
    return tuple(row ^ z ^ (mask if z & (1 << i) else 0)
                 for i, row in enumerate(a))


def mark(a, i):
    lo = (1 << i)-1
    return switch(delete(a, i), (a[i] & lo) | ((a[i] >> (i+1)) << i))


def key(a):
    adj = {j: NEIGHBORS[v] for j, v in enumerate(a)}
    return pynauty.certificate(pynauty.Graph(len(a), adjacency_dict=adj))


def marks(a):
    return [(key(g), g) for i in range(len(a)) for g in [mark(a, i)]]


def neighbors(a):
    ordinary = [INDEX[key(flip(a, i, j))] for i, j in edges(len(a))]
    incident = [INDEX[key(switch(a, 1 << i))] for i in range(len(a))]
    return ordinary + incident


def plain_neighbors(a):
    return [INDEX[certificate(flip(a, i, j))] for i, j in edges(len(a))]


def parallel(pool_size, fn, values):
    with ProcessPoolExecutor(max_workers=pool_size,
                             mp_context=multiprocessing.get_context("fork")) as p:
        yield from p.map(fn, values, chunksize=128)


def rooted(record, workers):
    global INDEX, NEIGHBORS
    m = record["reps"].shape[1]-1
    NEIGHBORS = tuple([j for j in range(m) if v & (1 << j)]
                      for v in range(1 << m))
    INDEX = {}
    reps = []
    owners = []
    ids = []
    for j, row in enumerate(parallel(workers, marks, map(tuple_int, record["reps"]))):
        for k, g in row:
            t = INDEX.setdefault(k, len(INDEX))
            if t == len(reps):
                reps.append(g)
                owners.append(j)
            assert owners[t] == j
            ids.append(t)
    order = np.asarray(ids, dtype=np.int32).reshape(-1, m+1)
    parent = np.asarray(owners, dtype=np.int32)
    assert len(reps) == len(INDEX)
    print("marked", m+1, len(reps), flush=True)
    adj = np.array(list(parallel(workers, neighbors, reps)), dtype=np.int32)
    return np.array(reps, dtype=np.uint16), order, parent, adj


def tuple_int(a):
    return tuple(map(int, a))


def ordinary(record, workers):
    global INDEX
    reps = list(map(tuple_int, record["reps"]))
    INDEX = {certificate(a): i for i, a in enumerate(reps)}
    assert len(INDEX) == len(reps)
    return np.array(list(parallel(workers, plain_neighbors, reps)), dtype=np.int32)


def scores(reps):
    # For each orientation return a table of best signed scores on
    # the survivor conditional on the magnitude of the new field.
    m = reps.shape[1]
    x = spins(m)
    fields = np.abs(x.sum(axis=1))
    ii, jj = np.triu_indices(m, 1)
    features = (x[:, ii] * x[:, jj]).T.copy()
    values = []
    for start in range(0, len(reps), 2048):
        r = reps[start:start+2048]
        a = (1 - 2*((r[:, ii] >> jj) & 1)).astype(np.int16)
        y = a @ features
        block = []
        for k in range(m % 2, m+1, 2):
            z = y[:, fields == k]
            block.extend([z.max(axis=1), -z.min(axis=1)])
        values.append(np.column_stack(block).astype(np.int8))
    return np.vstack(values).reshape(len(reps), -1, 2)


def validate(adjacency, coeff):
    for i, obs in enumerate(shells(coeff[0].astype(np.int64), adjacency)):
        assert np.array_equal(obs, coeff[i]), i


def reversible(adj, size):
    # Multiplicity equality for each ordered pair, separately by edge type.
    n, d = adj.shape
    fwd = np.arange(n, dtype=np.int64)[:, None]*n + adj
    code, mult = np.unique(fwd, return_counts=True)
    i, j = divmod(code, n)
    rev = np.searchsorted(code, n*j+i)
    assert np.array_equal(code[rev], n*j+i)
    assert np.array_equal(size[i]*mult, size[j]*mult[rev])


def build(path, workers):
    t0 = time.monotonic()
    high, low = load(10), load(9)
    assert 1 <= workers <= len(os.sched_getaffinity(0))
    print("numpy", np.__version__, "pynauty", pynauty.__version__,
          "workers", workers, flush=True)
    graphs, ids, parent, adj = rooted(high, workers)
    assert len(graphs) == 274668
    assert np.array_equal(parent[ids], np.broadcast_to(
        np.arange(len(high["reps"]))[:, None], ids.shape))
    degree = comb(9, 2)
    orbit_num = np.bincount(ids.ravel()) * high["sizes"][parent]
    size, remainder = divmod(orbit_num, 10)
    assert (size > 0).all() and size.sum() == 1 << degree and not remainder.any()
    print("neighbors", round(time.monotonic()-t0, 3), flush=True)
    reversible(adj[:, :degree], size)
    reversible(adj[:, degree:], size)

    # Forget the mark in two ways. Reconstruct all 46+37 old columns.
    a10 = parent[adj[ids[:, 0]]]
    assert np.array_equal(np.sort(parent[adj], axis=1), np.sort(a10, axis=1)[parent])
    validate(a10, high["coeff"])
    a9 = ordinary(low, workers)
    validate(a9, low["coeff"])
    small = np.full(len(parent), -1, dtype=np.int32)
    small[ids] = high["delete"]
    assert np.array_equal(small[ids], high["delete"])
    assert (small >= 0).all() and (small[adj[:, degree:]] == small[:, None]).all()
    assert np.array_equal(np.sort(small[adj[:, :degree]], axis=1),
                          np.sort(a9, axis=1)[small])
    print("both projections verified", round(time.monotonic()-t0, 3), flush=True)

    # Attaching the positive row adds exactly the magnitude of its field.
    table = scores(graphs)
    raw = table.max(axis=1)
    full = (table + np.arange(1, 10, 2)[None, :, None]).max(axis=1)
    assert np.array_equal(raw.max(axis=1), low["coeff"][0, small])
    assert np.array_equal(full.max(axis=1), high["coeff"][0, parent])
    assert np.array_equal(full, full[ids[:, 0]][parent])
    assert np.array_equal(raw, scores(low["reps"]).max(axis=1)[small])
    assert np.array_equal(full[ids[:, 0]], scores(high["reps"]).max(axis=1))

    with path.open("xb") as f:
        np.savez(f, adj=adj, ids=ids, parent=parent, small=small,
                 graphs=graphs, size=size, table=table, a9=a9, a10=a10)
    print("verified", round(time.monotonic()-t0, 3), sha256(path.read_bytes()).hexdigest(),
          flush=True)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--workers", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    build(args.out, args.workers)
