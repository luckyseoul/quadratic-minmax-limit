"""Exact finite tests of the code ratio, replication and two-vertex formula."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

import pytest


def spins(n):
    return product((-1, 1), repeat=n)


def bits(n):
    return product((0, 1), repeat=n)


def code(n):
    return {tuple(s ^ x[i] ^ x[j] for i, j in combinations(range(n), 2))
            for x in bits(n) for s in (0, 1)}


def form(signs, x):
    return sum(s * x[i] * x[j] for s, (i, j) in zip(signs, combinations(range(len(x)), 2)))


def match_polynomial(C, word, a, b):
    return sum(prod(a if x == y else b for x, y in zip(c, word)) for c in C)


@pytest.mark.parametrize("n", (3, 4, 5))
def test_code_cuts_and_bit_extraction(n):
    C = code(n)
    assert len(C) == 2**n
    d = comb(n, 2)
    q = 1 << (n + 1)
    minimum, best = d, q ** (d + 1)
    for w in bits(d):
        signs = tuple((-1) ** bit for bit in w)
        scores = [form(signs, x) for x in spins(n)]
        value = match_polynomial(C, w, q, 1)
        assert 2 * value == sum(q ** ((d + s * t) // 2) for t in scores for s in (-1, 1))
        best = min(best, value)
        minimum = min(minimum, max(map(abs, scores)))
    assert 2 * ((best.bit_length() - 1) // (n + 1)) - d == minimum


@pytest.mark.parametrize("n,a,b", [(3, 7, 2), (4, 5, 3), (4, 3, 1)])
def test_rounded_box(n, a, b):
    C = code(n)
    d = comb(n, 2)
    corners = {x: match_polynomial(C, x, a, b) for x in bits(d)}
    # The jth probability of 0 is (b + (a-b)*j/3)/(a+b).
    for r in product(range(4), repeat=d):
        p = [3 * b + (a - b) * j for j in r]
        value = sum(prod(y if x == 0 else 3 * (a + b) - y for x, y in zip(c, p)) for c in C)
        mixture = sum(v * prod(j if x == 0 else 3 - j for x, j in zip(w, r))
                      for w, v in corners.items())
        assert value == mixture
        assert value >= min(corners.values()) * 3**d


def ceil_ratio(a, b):
    return (a + b - 1) // b


@pytest.mark.parametrize("C,m,a,b", [
    (((0, 0), (0, 1), (1, 1)), 3, 5, 3),
    (((0, 0), (1, 1)), 6, 2, 1),
    (((0, 1, 0),), 4, 7, 2),
    (tuple(sorted(code(4))), 2, 5, 1),
])
def test_type_routing_cost(C, m, a, b):
    d = len(C[0])
    count = Counter(tuple(map(sum, zip(*words))) for words in product(C, repeat=m))
    total = 0
    for target in product(range(m + 1), repeat=d):
        need = prod(comb(m, r) for r in target)
        candidates = []
        for source, have in count.items():
            label = 1
            for r, w in zip(target, source):
                u, v = a**w * b**(m-w), a**r * b**(m-r)
                s, t = a**(m-w) * b**w, a**(m-r) * b**r
                assert u*s == v*t
                scale = max(ceil_ratio(v, u), ceil_ratio(t, s))
                assert scale == ceil_ratio(a ** abs(r-w), b ** abs(r-w))
                label *= scale
            candidates.append(ceil_ratio(need * label, have))
        total += min(candidates)
    worst = min(match_polynomial(C, x, a, b) for x in bits(d))
    assert total * worst**m >= (a + b) ** (d * m)
    # Use a rational upper bound on the square root for this check.
    root_up = next(k for k in range(m + 1) if k*k >= m)
    overhead = Fraction(a, b)**(2 * d * root_up) * 2**(d+2) * (m+1)**(2*d)
    assert total * worst**m <= overhead * (a + b) ** (d * m)


def cosh_scaled(k, limit):
    # 2**(limit+1) times cosh(k log 2).
    return (1 << (limit + k)) + (1 << (limit - k))


def extrema(B, k, limit):
    # Join edge positive after switching the last vertex.
    states = [(x, form(B, x)) for x in spins(k)]
    rows = list(spins(k))
    fields = [[sum(a*b for a, b in zip(row, x)) for x, _ in states] for row in rows]
    best_energy, best_partition = limit + 1, 1 << (3 * limit + k + 6)
    for r, first in enumerate(fields):
        for second in fields[r:]:
            vals = [u + y*h + z*g + y*z
                    for (_, u), h, g in zip(states, first, second) for y, z in spins(2)]
            best_energy = min(best_energy, max(map(abs, vals)))
            best_partition = min(best_partition, sum(cosh_scaled(j, limit) for j in vals))
    return best_energy, best_partition


def split_extrema(B, k, limit):
    states = [(x, form(B, x)) for x in spins(k)]

    def branch(support, join):
        energies, costs = [], []
        for row in spins(len(support)):
            vals = [(u+join, 2 * sum(a*x[i] for a, i in zip(row, support))) for x, u in states]
            energies.append(max(abs(u) + abs(v) for u, v in vals))
            costs.append(sum(cosh_scaled(u, limit) * cosh_scaled(v, limit) for u, v in vals))
        return min(energies), min(costs)

    energies, sums = [], []
    for flags in bits(k):
        pos = [i for i, f in enumerate(flags) if f]
        neg = [i for i, f in enumerate(flags) if not f]
        e, g = branch(pos, 1)
        f, h = branch(neg, -1)
        energies.append(max(e, f))
        sums.append(g+h)
    return min(energies), Fraction(min(sums), 1 << limit)


@pytest.mark.parametrize("k", (1, 2, 3, 4))
def test_two_vertices_all_bases(k):
    limit = comb(k+2, 2)
    for B in spins(comb(k, 2)):
        assert extrema(B, k, limit) == split_extrema(B, k, limit)


def test_negative_covariance_on_complete_base():
    c, s = Fraction(5, 4), Fraction(3, 4)
    one = c*c
    two = Fraction(17, 8)
    assert one**2 - two == s**4 > 0
