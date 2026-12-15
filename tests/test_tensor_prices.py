"""Finite checks of the fixed-order wire comparisons, using integer counts."""

from itertools import combinations, product
from math import comb, prod

import pytest


def signings(n):
    edges = tuple(combinations(range(n), 2))
    for signs in product((-1, 1), repeat=len(edges)):
        yield dict(zip(edges, signs))


def energy(graph, x):
    return sum(s * x[i] * x[j] for (i, j), s in graph.items())


def maximum(graph, n):
    return max(energy(graph, (1,) + rest) for rest in product((-1, 1), repeat=n - 1))


@pytest.mark.parametrize("n", (2, 3, 4))
def test_paired_sites_all_cuts(n):
    graphs = list(signings(n))
    best = [-10**6] * len(graphs)
    for cut in product((0, 1), repeat=2 * n):
        def d(i, j):
            return cut[i] ^ cut[j]

        pairs = {}
        for i, j in graphs[0]:
            a, b, c, f = 2 * i, 2 * i + 1, 2 * j, 2 * j + 1
            pairs[i, j] = d(a, f) + d(b, c) - d(a, c) - d(b, f)
            assert pairs[i, j] == 2 * (cut[a] - cut[b]) * (cut[c] - cut[f])
        for idx, graph in enumerate(graphs):
            score = sum(s * pairs[e] for e, s in graph.items())
            best[idx] = max(best[idx], score)
    assert best == [2 * maximum(g, n) for g in graphs]


def triangle(a, b, c):
    return 2 * max(a, b, c) <= a + b + c


def test_quadrilateral_matching_bound():
    # All integral pseudometrics through diameter 6 satisfying the required
    # diagonal bound. Also check that the triangle inequalities alone fail.
    rejected = 0
    for r, t, a, b, c, f in product(range(7), repeat=6):
        if not (triangle(a, b, r) and triangle(c, f, r)
                and triangle(a, c, t) and triangle(b, f, t)):
            continue
        e = a + b + c + f - r - t
        assert max(abs(a - f), abs(b - c)) <= e
        if r * r + t * t > a * a + b * b + c * c + f * f:
            rejected += min(a + f, b + c) > 3 * e
            continue
        assert min(a + f, b + c) <= 3 * e
    assert rejected > 0


@pytest.mark.parametrize("n", (2, 3, 4, 5))
def test_rank_ratio_at_separated_anchor_cuts(n):
    q = 1 << (2 * n)
    for x in product((-1, 1), repeat=n):
        rank_x = prod(q * (q ** (z == 1) + q ** (z == -1)) ** 2 for z in x)
        rank_y = prod((q + 1) ** 2 * q ** (z == 1) * q ** (z == -1) for z in x)
        assert rank_x == rank_y
        for graph in signings(n):
            a, b = rank_x, rank_y
            for (i, j), sign in graph.items():
                wire = 4 if x[i] != x[j] else 1
                a *= 2 if sign == 1 else wire
                b *= wire if sign == 1 else 2
            score = energy(graph, x)
            assert a << max(-score, 0) == b << max(score, 0)


def route_term(graph, m, counts):
    """Consume integer wires directly. The two anchors have indices n,n+1."""
    n = len(counts)
    demand = {}
    supply = {}
    for i, k in enumerate(counts):
        for u, c in ((n, k), (n + 1, 2 * m - k)):
            demand[i, u] = 2 * n * max(c - m, 0)
            supply[i, u] = 2 * n * max(m - c, 0)
    colors = [n + int(k > m) for k in counts]
    for edge, sign in graph.items():
        demand[edge] = 2 * m * (sign == -1)
        supply[edge] = 2 * m * (sign == 1)
    for (i, j), sign in graph.items():
        u, v = colors[i], colors[j]
        if sign == -1 and u == v:
            out, first, second = (i, j), (i, u), (j, v)
        elif sign == 1 and u != v:
            out, first, second = (i, v), (i, j), (j, v)
        else:
            continue
        assert set(first) ^ set(second) == set(out)
        num = min(demand[out], supply[first], supply[second])
        supply[first] -= num
        supply[second] -= num
        demand[out] -= num
    assert min(demand.values()) >= 0 and min(supply.values()) >= 0
    paid = sum(demand.values())
    spin = [1 if u == n else -1 for u in colors]
    capacity = sum(max(2 * n * abs(k - m), 2 * (n - 1) * m) for k in counts)
    assert paid + m * sum(graph.values()) <= m * energy(graph, spin) + capacity
    return paid


@pytest.mark.parametrize("n,m", ((2, 6), (3, 3), (4, 1), (4, 2), (5, 1)))
def test_integer_global_labels(n, m):
    q = 1 << (2 * n)
    terms = [(counts, prod(comb(2 * m, k) for k in counts))
             for counts in product(range(2 * m + 1), repeat=n)]
    assert sum(weight for _, weight in terms) == 4 ** (n * m)
    for graph in signings(n):
        target = 0
        for counts, weight in terms:
            paid = route_term(graph, m, counts)
            target += weight << paid
        nplus = sum(v == 1 for v in graph.values())
        target *= q ** (n * m) << (m * nplus)
        source = (q + 1) ** (2 * n * m) << (m * (len(graph) - nplus))
        lower = source << (m * maximum(graph, n))
        assert lower <= target <= 3 ** n * lower


@pytest.mark.parametrize("n,m", ((2, 1), (3, 8), (10, 40), (101, 100)))
def test_vertex_label_budget(n, m):
    q = 1 << (2 * n)
    summed = sum(comb(2 * m, k) << max(2 * n * abs(k - m), 2 * (n - 1) * m)
                 for k in range(2 * m + 1))
    assert q ** m * summed <= 3 * (q + 1) ** (2 * m)
