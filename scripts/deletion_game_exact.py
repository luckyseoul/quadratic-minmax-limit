"""Exact law of the deletion game under independent sign flips, n <= 10.

Run as a script with NumPy and pynauty. This computes the distribution
on switching and permutation classes, without using an optimality table.
"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import chain
import json
from math import comb
import multiprocessing
from pathlib import Path

import numpy as np
import pynauty

from deletion_game_common import c4_by_vertex, delete, edges, flip, predictor_costs, respond

RATES = [(0, 1), (1, 64), (1, 16), (1, 8), (1, 4), (3, 8), (1, 2)]


def certificate(a):
    """Colors distinguish original vertices and their two spin labels.

    Every center is linked to the two spins at that vertex. Two spins
    on distinct vertices are linked iff their product equals A_ij.
    """
    n = len(a)
    adj = {i: [n + 2 * i, n + 2 * i + 1] for i in range(n)}
    for i, row in enumerate(a):
        adj[n + 2 * i] = []
        adj[n + 2 * i + 1] = []
        for j in range(i + 1, n):
            neg = (row >> j) & 1
            adj[n + 2 * i].append(n + 2 * j + neg)
            adj[n + 2 * i + 1].append(n + 2 * j + 1 - neg)
    colors = [set(range(n)), set(range(n, 3 * n))]
    graph = pynauty.Graph(3 * n, adjacency_dict=adj, vertex_coloring=colors)
    return pynauty.certificate(graph)


def extensions(a):
    """Arbitrary last row, up to the last switch fixing its first sign."""
    n = len(a)
    result = {}
    for code in range(0, 1 << n, 2):
        b = tuple(v | (((code >> j) & 1) << n) for j, v in enumerate(a)) + (code,)
        result.setdefault(certificate(b), b)
    return list(result.values())


def neighbors(a):
    m, count, field, saved = respond(a)
    n = len(a)
    adj = [_index[certificate(flip(a, i, j))] for i, j in edges(n)]
    small = [_prev[certificate(delete(a, i))] for i in range(n)] if n >= 3 else []
    return adj, small, m, count, field, saved


def classes(old, workers):
    # The set of all classes of order n is obtained by extending each
    # order n-1 representative. Each neighbor is checked against the map.
    global _index, _prev
    context = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
        expanded = pool.map(extensions, old, chunksize=1)
        reps = {}
        for a in chain.from_iterable(expanded):
            reps.setdefault(certificate(a), a)
    _prev = {certificate(a): i for i, a in enumerate(old)}
    _index = dict(zip(reps, range(len(reps)), strict=True))
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
        rows = list(pool.map(neighbors, reps.values(), chunksize=12))
    return list(reps.values()), rows


def validate(reps, adj, m, small, old_m):
    """Check connectivity, orbit multiplicities, and the deletion identities."""
    n = len(reps[0])
    d = comb(n, 2)
    assert len(adj) == len(reps) and len(adj[0]) == d
    assert reps[0] == (0,) * n and m[0] == d
    assert np.all(abs(m[adj] - m[:, None]) <= 2)
    if n >= 3:
        assert np.all(old_m[small] <= m[:, None])
    counts = [Counter(map(int, row)) for row in adj]
    sizes = {0: 1}
    todo = [0]
    while todo:
        i = todo.pop()
        for j, c in counts[i].items():
            mult, r = divmod(sizes[i] * c, counts[j][i])
            assert not r
            if j not in sizes:
                todo.append(j)
                sizes[j] = mult
            assert sizes[j] == mult
    assert len(sizes) == len(reps)
    assert sum(sizes.values()) == 1 << (d - n + 1)
    return [sizes[j] for j in range(len(reps))]


def shells(z, adj, transpose=False):
    """A_k sums a function over all ways to reverse k distinct edges."""
    d = adj.shape[1]
    assert d <= 45
    prev = np.zeros_like(z)
    current = z
    for k in range(d + 1):
        assert current.min() >= 0
        yield current
        if k == d:
            break
        if transpose:
            a1 = np.zeros_like(z)
            for j in range(d):
                np.add.at(a1, adj[:, j], current)
        else:
            a1 = current[adj].sum(axis=1)
        # Flipping one of the k+1 new edges removes it from the old set.
        # Flipping outside a (k-1)-set counts the second term below.
        following, rem = np.divmod(a1 - (d - k + 1) * prev, k + 1)
        assert not rem.any()
        prev, current = current, following


def weights(d, u, v):
    return [u ** k * (v - u) ** (d - k) for k in range(d + 1)]


def apply_weights(columns, u, v):
    vals = np.zeros(len(columns[0]), dtype=object)
    for c, w in zip(columns, weights(len(columns) - 1, u, v), strict=True):
        if w:
            vals += c.astype(object) * w
    return vals


def fourier(columns):
    """Exact coefficient of (1-2q)^4, omitting the denominator 2^d."""
    d = len(columns) - 1
    values = np.zeros(len(columns[0]), dtype=object)
    for k, c in enumerate(columns):
        mul = sum((-1) ** j * comb(k, j) * comb(d - k, 4 - j) for j in range(5))
        values += c.astype(object) * mul
    return values


def extra_counts(n, rows, m, adj, sizes, columns):
    """Check the four-cycle term and signed change formula at every class."""
    d = comb(n, 2)
    cyclic = [int(c4_by_vertex(a).sum()) // 4 for a in rows]
    fourth = fourier(columns)
    assert cyclic[0] == 3 * comb(n, 4)
    assert all(z * cyclic[0] == c * fourth[0] for c, z in zip(cyclic, fourth, strict=True))
    assert np.array_equal(m[adj].sum(axis=1), columns[1])
    assert np.array_equal(m, columns[-1])
    assert sum(int(v) * s for v, s in zip(m, sizes, strict=True)) * (1 << (n - 1)) == (
        sum(map(int, [c[0] for c in columns])))
    return {"fourth_coefficient": str(Fraction(fourth[0], cyclic[0] * 2**d)),
            "min_four_cycles": min(cyclic)}


def weighted_law(idx, rows, adj, u, v, routes):
    n = len(rows[idx][4])
    d = comb(n, 2)
    if u and idx not in routes:
        point = np.zeros(len(rows), dtype=np.int64)
        point[idx] = 1
        routes[idx] = list(shells(point, adj, transpose=True))
        for k, c in enumerate(routes[idx]):
            assert c.sum() == comb(d, k)
    if u:
        law = apply_weights(routes[idx], u, v)
    else:
        law = [0] * len(rows)
        law[idx] = v ** d
    assert sum(law) == v ** d
    # Each observation has a weight for the whole orbit. No resampling.
    joint = Counter()
    pointwise = Counter()
    wins = Counter()
    for k, weight in enumerate(law):
        if not weight:
            continue
        _, _, m, count, field, saved = rows[k]
        wins[count] += weight
        pointwise[max(saved)] += weight
        for h, b in zip(field, saved, strict=True):
            joint[m, h, b] += weight
    return {
        "winning_pairs": sorted([int(c), w] for c, w in wins.items()),
        "adaptive_saving": sorted([int(b), w] for b, w in pointwise.items()),
        "score_tie_min_saving": sorted([f, h, b, w] for (f, h, b), w in joint.items()),
    }


def order(n, workers, old, old_m, old_cols, out):
    d = comb(n, 2)
    reps, rows = classes(old, min(workers, max(1, len(old))))
    adj = np.array([r[0] for r in rows], dtype=np.int32)
    small = np.array([r[1] for r in rows], dtype=np.int32)
    m = np.array([r[2] for r in rows], dtype=np.int64)
    sizes = validate(reps, adj, m, small, old_m)
    if n >= 3:
        actual = np.array([r[5] for r in rows])
        assert np.array_equal(m[:, None] - old_m[small], actual)
    cols = list(shells(m, adj))
    print("classes", n, len(reps), flush=True)
    if n < 4:
        return reps, m, cols
    data = {"n": n, "classes": len(reps), "rates": [],
            "zero_min": int(m.min()), **extra_counts(n, reps, m, adj, sizes, cols)}
    routes = {}
    for u, v in RATES:
        score = apply_weights(cols, u, v)
        best = min(score)
        idxs = [k for k, s in enumerate(score) if s == best]
        old_score = apply_weights(old_cols, u, v)
        res = {"q": [u, v], "den": v ** d, "min": best, "indices": idxs,
               "increment": best - min(old_score) * v ** (n - 1)}
        if u * 2 == v:
            res["indices"] = "all"
            assert len(idxs) == len(reps)
            idxs = [0]  # All templates have exactly the same law.
        plays = []
        for idx in idxs:
            sub = small[idx]
            pred = predictor_costs(reps[idx], u, v, old_m[sub], old_cols[1][sub])
            saves = [best - old_score[k] * v ** (n - 1) for k in sub]
            law = weighted_law(idx, rows, adj, u, v, routes)
            assert sum(f * w for f, _, _, w in law["score_tie_min_saving"]) == n * best
            assert sum(b * w for _, _, b, w in law["score_tie_min_saving"]) == sum(saves)
            assert max(saves) <= res["increment"]
            plays.append({"idx": idx, "masks": reps[idx], "size": sizes[idx],
                          "clean_score": int(m[idx]), "c4": int(c4_by_vertex(reps[idx]).sum()) // 4,
                          "saving": saves, "cost": pred, **law})
        res["games"] = plays
        data["rates"].append(res)
    # Store all class polynomials so fresh q can be tested without running the search.
    # Each entry is a sum over the C(d,k) distinct k-flips, not an average.
    with (out / f"polynomials_{n}.npz").open("xb") as f:
        np.savez_compressed(f, reps=np.array(reps, dtype=np.uint16),
                            coeff=np.stack(cols), delete=small, sizes=np.array(sizes))
    with (out / f"games_{n}.json").open("x") as f:
        json.dump(data, f, separators=(",", ":"), sort_keys=True)
        f.write("\n")
    return reps, m, cols


def main():
    ap = ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=36)
    ap.add_argument("--last", type=int, choices=range(4, 11), default=10)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False)
    old, old_m, old_cols = [(0,)], None, None
    for n in range(2, args.last + 1):
        old, old_m, old_cols = order(n, args.workers, old, old_m, old_cols, args.out)


if __name__ == "__main__":
    main()
