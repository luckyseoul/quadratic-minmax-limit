"""Interval certificate via formal polynomial division and positive coefficients.

The input polynomials count the sum of scores on each Hamming shell, with no
binomial normalization. This verifier also certifies a lower bound for every
decision tree observing at most two individual signs, by optimizing each
transformed coefficient separately.
"""

from argparse import ArgumentParser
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
from deletion_game_exact import certificate
from deletion_game_interval import transform


E = edges(10)
PANELS = [(31, 33, 512), (63, 65, 1024), (127, 129, 2048),
          (255, 257, 4096), (511, 513, 8192)]


def split(rows):
    """Rows for changing template bits in little-endian order.

    Replace each template bit successively by a prescribed outcome of the
    corresponding indicator of reversal relative to the original template.
    """
    n = len(rows)
    assert n == 1 << (n.bit_length() - 1)
    a = np.array(rows, dtype=object)
    for j in range(n.bit_length() - 1):
        other = np.arange(n) ^ (1 << j)
        # Solve a[u] = next[u] + z next[u^j], then check every coefficient.
        result = a[:, :-1].copy()
        for k in range(1, result.shape[1]):
            result[:, k] -= result[other, k - 1]
        assert np.array_equal(a[:, -1], result[other, -1])
        assert np.all(result >= 0)
        a = result
    return a


@cache
def full_coeff(i, changes):
    a = SURVIVOR[i]
    for j in changes:
        u, v = E[j]
        if i not in (u, v):
            a = flip(a, u - (u > i), v - (v > i))
    return PADDED[INDEX[certificate(a)]]


def masses(ids, vertex):
    k = len(ids)
    raw = [full_coeff(vertex, tuple(j for h, j in enumerate(ids) if mask >> h & 1))
           for mask in range(1 << k)]
    solved = split(raw)
    cost = np.zeros((1 << k, 46), dtype=object)
    for a, row in enumerate(solved):
        start = a.bit_count()
        cost[a, start:start + len(row)] = row
    assert np.array_equal(cost.sum(axis=0), raw[0])
    return cost


def two_edge_bound(first):
    result = {}
    for j in range(45):
        if j == first:
            continue
        candidates = np.stack([masses((first, j), i) for i in range(10)])
        for panel in PANELS:
            mid = np.min(candidates @ MAP[panel], axis=0)
            branches = np.stack([mid[0] + mid[2], mid[1] + mid[3]])
            if panel in result:
                result[panel] = np.minimum(result[panel], branches)
            else:
                result[panel] = branches
    return {panel: v.sum(axis=0) for panel, v in result.items()}


def certify(coeff, sign):
    out = {}
    for panel in PANELS:
        low, high, den = panel
        scaled = coeff @ MAP[panel]
        ratios = [Fraction(sign * v, 20 * comb(45, j) * den**45) for j, v in enumerate(scaled)]
        out[f"{low}-{high}/{den}"] = str(min(ratios))
        if min(ratios) > 0:
            break
    return out


def prices(data, table, workers):
    global SURVIVOR, PADDED, INDEX, MAP
    at = table["full_index"]
    with np.load(data / "polynomials_10.npz") as f:
        assert list(map(int, f["reps"][at])) == table["full"]
        M = f["coeff"][:, at].astype(object)
    with np.load(data / "polynomials_9.npz") as f:
        INDEX = {certificate(tuple(map(int, b))): i for i, b in enumerate(f["reps"])}
        assert len(INDEX) == 2038
        PADDED = np.array([np.convolve(v.astype(object), [comb(9, j) for j in range(10)])
                           for v in f["coeff"].T])
    MAP = {panel: transform(45, *panel) for panel in PANELS}
    SURVIVOR = [delete(table["full"], i) for i in range(10)]
    center = np.array([15**(45 - k) for k in range(46)], dtype=object)
    assert Fraction(M @ center, 16**45) == Fraction(table["score"])
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as pool:
        pairs = list(pool.map(two_edge_bound, range(45)))
    low_margins = {}
    for panel in PANELS:
        low, high, den = panel
        best = np.min(np.stack([row[panel] for row in pairs]), axis=0)
        slack = 20 * best - 17 * (M @ MAP[panel])
        min_slack = min(Fraction(v, 20 * comb(45, j) * den**45) for j, v in enumerate(slack))
        low_margins[f"{low}-{high}/{den}"] = str(min_slack)
        if min_slack > 0:
            break
    result = {"two_inspection_shortfall": low_margins, "witnesses": {}}

    def record(name, ids, moves, rule, known=None):
        costs = {i: masses(tuple(ids), i) for i in set(moves)}
        total = sum(costs[moves[rule(mask)]][mask] for mask in range(1 << len(ids)))
        value = Fraction((M - total) @ center, 16**45)
        if known is not None:
            assert value == Fraction(known["saving"])
        margin = 17 * M - 20 * total
        assert Fraction(margin @ center, 20 * 16**45) == value - Fraction(table["target"])
        result["witnesses"][name] = dict(edges=[E[j] for j in ids], delete=moves,
            saving=str(value), margin_lower_bound=certify(margin, 1),
            signed_margin_numerators=list(map(int, margin)))
        return value

    base = table["depths"][2]["predetermined"]
    record("triple", [E.index(tuple(e)) for e in base["inspected"]], base["delete"],
           lambda a: a, base)
    for kind in ("parity", "any"):
        row = table["row_queries"][kind]["best"]
        record(kind, [E.index(tuple(e)) for e in row["inspected"]], row["delete"],
               (lambda a: a.bit_count() % 2) if kind == "parity" else (lambda a: int(a > 0)), row)

    # For a single selected row compare all nonempty subproducts. The full
    # pattern sufficient statistic is marginalized, so no new shell inversion
    # is required. Also optimize one arbitrary bit depending on this row.
    ids = tuple(range(9))
    branch = np.stack([masses(ids, i) @ center for i in range(10)], axis=1)
    fixed = branch.sum(axis=0)
    assert len(set(fixed)) == 1
    transform_row = branch.copy()
    for j in range(9):
        a = np.array([i for i in range(512) if (i >> j) & 1 == 0])
        b = a ^ (1 << j)
        transform_row[a], transform_row[b] = transform_row[a] + transform_row[b], transform_row[a] - transform_row[b]
    thresholds = []
    for width in range(1, 10):
        opts = []
        for subset in combinations(ids, width):
            c = transform_row[sum(1 << j for j in subset)]
            pos, neg = int(np.argmin(c)), int(np.argmax(c))
            delta = int(c[neg] - c[pos])
            assert delta % 2 == 0
            opts.append((fixed[0] - delta // 2, subset, [pos, neg]))
        cost, subset, moves = min(opts)
        val = Fraction(M @ center - cost, 16**45)
        thresholds.append(dict(size=width, saving=str(val), edges=[E[j] for j in subset],
                          delete=moves, reaches=sum(20 * c <= 17 * (M @ center) for c, _, _ in opts)))
        if thresholds[-1]["reaches"] and not any(x["reaches"] for x in thresholds[:-1]):
            assert record("short_product", subset, moves, lambda a: a.bit_count() % 2) == val
    result["row_zero_subproducts"] = thresholds
    cost, i, j = min((int(np.minimum(branch[:, i], branch[:, j]).sum()), i, j)
                     for i, j in combinations(range(10), 2))
    moves = [int(i if v[i] <= v[j] else j) for v in branch]
    val = Fraction(M @ center - cost, 16**45)
    assert record("best_row_bit", ids, moves, lambda a: a) == val
    result["best_row_bit_deletions"] = [i, j]
    result["always_same_action_by_count"] = [
        sorted({moves[h] for h in range(512) if h.bit_count() == k}) for k in range(10)]
    return result


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("record", type=Path)
    p.add_argument("--workers", type=int, default=24)
    a = p.parse_args()
    print(json.dumps(prices(a.folder, json.loads(a.record.read_text()), a.workers), indent=2))
