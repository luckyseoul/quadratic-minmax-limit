"""Exact adaptive inspections of the recorded order-ten optimum at q = 1/16.

Use the stored order-nine shell polynomials. Compare best deletions after
inspection of selected final flips. The queries never change a survivor.
"""

from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb
import json
import multiprocessing
from pathlib import Path

import numpy as np

from deletion_game_common import delete, edges, flip
from deletion_game_exact import apply_weights, certificate


EDGE = edges(10)
DEN = 16**45


def changed_label(i, subset):
    """Class label of the survivor after prescribed template reversals."""
    b = SURVIVOR[i]
    for eid in subset:
        u, v = EDGE[eid]
        assert i not in (u, v)
        b = flip(b, u - (u > i), v - (v > i))
    return LABEL[certificate(b)]


def chunk(args):
    i, size, first = args
    chosen = [j for j in range(first + 1, len(EDGE)) if i not in EDGE[j]]
    return [(i, (first,) + more, changed_label(i, (first,) + more))
            for more in combinations(chosen, size - 1)]


def table(at, depth, workers):
    global SURVIVOR
    SURVIVOR = [delete(at, i) for i in range(10)]
    data = [{(): changed_label(i, ())} for i in range(10)]
    tasks = [(i, k, j) for k in range(1, depth + 1)
             for i in range(10) for j in range(45) if i not in EDGE[j]]
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as pool:
        for batch in pool.map(chunk, tasks, chunksize=2):
            for i, ids, label in batch:
                data[i][ids] = label
    assert all(len(t) == sum(comb(36, k) for k in range(depth + 1)) for t in data)
    return data


def inverse(values, bits):
    """Remove noise on bits axes. At each axis, invert [[15,1],[1,15]]/16."""
    arr = np.array(values, dtype=object)
    assert arr.shape == (1 << bits,) and all(isinstance(c, int) for c in arr)
    for k in range(bits):
        ids = np.arange(len(arr)) ^ (1 << k)
        left = arr
        numerator = 15 * left - left[ids]
        assert not (numerator % 14).any()
        arr = numerator // 14
        assert (arr >= 0).all() and np.array_equal(15 * arr + arr[ids], 16 * left)
    return arr


@cache
def patterns(k):
    return tuple(tuple(j for j in range(k) if mask >> j & 1) for mask in range(1 << k))


def mass_costs(ids, i):
    """Expected survivor score times indicator of each answer, scaled by DEN."""
    relevant = [h for h, eid in enumerate(ids) if i not in EDGE[eid]]
    r = len(relevant)
    cond = []
    for positions in patterns(r):
        subset = tuple(ids[relevant[j]] for j in positions)
        label = LABELS[i].get(subset)
        if label is None:
            label = changed_label(i, subset)
        cond.append(PRICE[label])
    given = inverse(cond, r)
    k = len(ids)
    mass = []
    for a in range(1 << k):
        small = sum(((a >> h) & 1) << j for j, h in enumerate(relevant))
        z = given[small] * 15**(k - a.bit_count()) * 16**(9 - k)
        mass.append(z)
    assert sum(mass) == PRICE[LABELS[i][()]] * 16**9
    return mass


def leaf(ids):
    costs = list(zip(*(mass_costs(ids, i) for i in range(10))))
    low = [min(row) for row in costs]
    moves = [row.index(v) for row, v in zip(costs, low)]
    par = [[sum(row[i] for a, row in enumerate(costs) if a.bit_count() % 2 == h)
            for i in range(10)] for h in (0, 1)]
    best = [min(col) for col in par]
    act = [col.index(v) for col, v in zip(par, best)]
    return ids, low, moves, sum(best), act


def child(ids, j, a, bit):
    h = sum(x < j for x in ids)
    idx = (a & ((1 << h) - 1)) | (bit << h) | ((a >> h) << (h + 1))
    return ids[:h] + (j,) + ids[h:], idx


def saved(cost):
    return dict(saving=str(Fraction(FULL - cost, DEN)),
                margin=str(Fraction(17 * FULL - 20 * cost, 20 * DEN)),
                reaches=20 * cost <= 17 * FULL)


def optimal(leaves, depth):
    # Minimize conditional cost times history probability. Both children
    # include the probability of that answer and can choose different moves.
    values = {ids: v[0] for ids, v in leaves.items() if len(ids) == depth}
    pointers = {}
    for k in range(depth - 1, -1, -1):
        new = {}
        for ids in combinations(range(45), k):
            costs = []
            for a in range(1 << k):
                opts = []
                for j in range(45):
                    if j in ids:
                        continue
                    idx, x = child(ids, j, a, 0)
                    _, y = child(ids, j, a, 1)
                    opts.append((values[idx][x] + values[idx][y], j))
                v, pointers[ids, a] = min(opts)
                costs.append(v)
            new[ids] = costs
        values = new

    def tree(ids, a):
        if len(ids) == depth:
            return leaves[ids][1][a]
        j = pointers[ids, a]
        return dict(edge=EDGE[j], keep=tree(*child(ids, j, a, 0)),
                    flip=tree(*child(ids, j, a, 1)))

    return dict(**saved(values[()][0]), tree=tree((), 0))


def scopes():
    for i in range(10):
        yield tuple(k for k, e in enumerate(EDGE) if i in e)


def row_aggregate(ids):
    results = {}
    costs = list(zip(*(mass_costs(ids, i) for i in range(10))))
    for kind in ("parity", "any", "count", "pattern"):
        sums = defaultdict(lambda: [0] * 10)
        for a, c in enumerate(costs):
            branch = dict(parity=a.bit_count() % 2, any=int(a > 0),
                          count=a.bit_count(), pattern=a)[kind]
            for i in range(10):
                sums[branch][i] += c[i]
        best = [min(row) for _, row in sorted(sums.items())]
        acts = [row.index(min(row)) for _, row in sorted(sums.items())]
        results[kind] = dict(**saved(sum(best)), inspected=[EDGE[j] for j in ids],
                             delete=acts if kind != "pattern" else None)
    return results


def solve(folder, workers, depth):
    global LABEL, LABELS, PRICE, FULL
    distance = json.loads((folder / "distance.json").read_text())
    assert distance["den"] == DEN and distance["q"] == [1, 16]
    FULL = distance["optimum"]
    root = tuple(distance["full"])
    with np.load(folder / "polynomials_9.npz") as z:
        LABEL = {certificate(tuple(map(int, x))): i for i, x in enumerate(z["reps"])}
        PRICE = apply_weights(z["coeff"], 1, 16)
        assert len(LABEL) == len(PRICE) == 2038
    LABELS = table(root, depth, workers)
    baseline = [PRICE[x[()]] * 16**9 for x in LABELS]
    assert len(set(baseline)) == 1
    assert FULL - baseline[0] == distance["layers"][0]["best_saving"]
    result = dict(order=10, full_index=distance["full_index"], full=root, rate="1/16",
                  score=str(Fraction(FULL, DEN)), target=str(Fraction(3 * FULL, 20 * DEN)),
                  fixed=saved(baseline[0]), depths=[], row_queries={})
    ctx = multiprocessing.get_context("fork")
    for k in range(1, depth + 1):
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as pool:
            leaves = {row[0]: row[1:] for row in pool.map(
                leaf, combinations(range(45), k), chunksize=64)}
        assert len(leaves) == comb(45, k)
        fixed, fids = min((sum(v[0]), ids) for ids, v in leaves.items())
        parity, pids = min((v[2], ids) for ids, v in leaves.items())
        result["depths"].append(dict(
            k=k, count=len(leaves), adaptive=optimal(leaves, k),
            predetermined=dict(**saved(fixed), inspected=[EDGE[j] for j in fids],
                               delete=leaves[fids][1]),
            parity=dict(**saved(parity), inspected=[EDGE[j] for j in pids],
                        delete=leaves[pids][3]),
            successful_subsets=sum(20 * sum(v[0]) <= 17 * FULL for v in leaves.values()),
            successful_products=sum(20 * v[2] <= 17 * FULL for v in leaves.values())))
        del leaves
    with ProcessPoolExecutor(max_workers=min(workers, 10), mp_context=ctx) as pool:
        rows = list(pool.map(row_aggregate, scopes()))
    for name in rows[0]:
        bucket = [r[name] for r in rows]
        result["row_queries"][name] = dict(
            best=max(bucket, key=lambda item: Fraction(item["saving"])),
            distinct=len({x["saving"] for x in bucket}), reaching=sum(x["reaches"] for x in bucket))
    return result


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--workers", type=int, default=24)
    parser.add_argument("--depth", type=int, default=3, choices=range(1, 5))
    args = parser.parse_args()
    print(json.dumps(solve(args.folder, args.workers, args.depth), indent=2))
