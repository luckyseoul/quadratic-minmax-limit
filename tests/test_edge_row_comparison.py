"""Finite checks of row comparison with penalized random old-edge tests."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, log, prod

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


@lru_cache(None)
def cube(n):
    return tuple(signs(n))


@lru_cache(None)
def edges(n):
    return tuple(combinations(range(n), 2))


def products(x):
    return tuple(x[i]*x[j] for i, j in edges(len(x)))


def hamming(x, y):
    return (len(x)-dot(x, y))//2


@pytest.mark.parametrize("n", [8, 9, 12, 16, 17])
@pytest.mark.parametrize("pattern", [0, 1, 2])
def test_replace_one_coordinate_in_ball(n, pattern):
    # Multiply through by 9 to keep both tests integral, using p=8/9.
    offsets = [tuple(-1 if i in subset else 1 for i in range(n))
               for k in range(n//8+1) for subset in combinations(range(n), k)]
    weights = [(pattern+2)*((index*197+3) % 17)-5 for index in range(n)]
    scores = [dot(weights, x)//(pattern+1) for x in offsets]
    for i in range(n):
        linear = sum(max(u+12*b*x[i] for u, x in zip(scores, offsets, strict=True))
                     for b in (-1, 1))
        edges_sum = sum(max(u+16*b*x[i]*x[j] for u, x in zip(scores, offsets, strict=True))
                        for j in range(n) for b in (-1, 1))
        assert linear*n <= edges_sum
        if pattern == 1:
            assert linear == max(scores[k]+scores[l]+12*abs(x[i]-y[i])
                                 for k, x in enumerate(offsets)
                                 for l, y in enumerate(offsets))


@pytest.mark.parametrize("n,steps", [(2, 2), (2, 4), (3, 2), (3, 3)])
def test_dropping_repeats_and_averaging_indicators(n, steps):
    # Smaller sample counts exercise both Jensen steps including missing sites.
    xs = cube(n)
    scores = [sum((k % 3-1)*z for k, z in enumerate(products(x))) for x in xs]
    p = 1-F(n-1, n)**steps
    total = reduced = 0
    for indices in product(range(n), repeat=steps):
        first = [indices.index(i) for i in set(indices)]
        for js in product(range(n), repeat=steps):
            rows = [[2*x[i]*x[j] for i, j in zip(indices, js, strict=True)] for x in xs]
            for b in cube(steps):
                total += max(u+dot(b, row) for u, row in zip(scores, rows, strict=True))
                reduced += max(u+sum(b[l]*row[l] for l in first)
                               for u, row in zip(scores, rows, strict=True))
    all_sites = sum(max(u+2*p*sum(b[i]*x[i]*x[j] for i, j in enumerate(js))
                        for u, x in zip(scores, xs, strict=True))
                    for js in product(range(n), repeat=n) for b in cube(n))
    assert total >= reduced
    assert F(reduced, (2*n**2)**steps) >= all_sites/(2*n)**n


@pytest.mark.parametrize("n", [4, 7, 8, 9])
@pytest.mark.parametrize("pattern", [0, 1])
def test_even_deficit_partition(n, pattern):
    weight = tuple(((5*k+pattern) % 7)-3 for k in range(comb(n, 2)))
    score = {x: dot(weight, products(x)) for x in cube(n)}
    top = max(score.values())
    deficit = {x: top-v for x, v in score.items()}
    remaining = set(score)
    centers = []
    while remaining:
        y = min(remaining, key=lambda x: (deficit[x], x))
        pos = {x for x in remaining if 8*hamming(x, y) <= n}
        neg = {tuple(-a for a in x) for x in pos}
        assert not pos & neg and neg <= remaining
        assert min(deficit[x] for x in neg) == deficit[y]
        remaining.difference_update(pos | neg)
        for z in centers:
            k = hamming(z, y)
            assert n < 8*k < 7*n
            assert 64*k*(n-k) >= 7*n*n
            assert deficit[z] <= deficit[y]
        centers.append(y)
    assert len(centers) <= 2**(n-1)


def test_packing_constants():
    r = 65536
    assert 2*r*(F(7, 32)-F(1, 10))**2 >= 3 > log(8)
    assert F(2*r, 5*256) >= 100
    assert F(2*r, 5*64) >= 10
    assert 1 + F(8, 17) < 2  # integral test at exponent 25/8
    assert 16*F(22, 14) < 36


def scores(n, s, b, changes):
    return {x: s*dot(b, products(x)) + sum(2*t*x[i]*x[j] for t, i, j in changes)
            for x in cube(n)}


@pytest.mark.parametrize("n", [3, 4, 5])
@pytest.mark.parametrize("s", [-1, 1])
@pytest.mark.parametrize("changes", [(), ((1, 0, 1), (1, 1, 0), (-1, 2, 2), (1, 2, 1))])
def test_switch_partition_and_next_cost(n, s, changes):
    winners = {}
    gain_counts = Counter()
    for b in signs(comb(n, 2)):
        f = scores(n, s, b, changes)
        x = max(f, key=f.get)
        y = tuple(s*v for v in products(x))
        gaps = [f[x]-max(f[z] for z in f if x[i]*x[j] != z[i]*z[j]) for i, j in edges(n)]
        needed = {e for e, g in enumerate(gaps) if g < 4}
        positive = {e for e in needed if b[e] == y[e]}
        assert len(needed) <= 2*len(positive)+2*len(changes)
        winners[b] = y, positive
        for e, (i, j) in enumerate(edges(n)):
            total = sum(max(u+2*t*z[i]*z[j] for z, u in f.items())
                        for t in (-1, 1))-2*f[x]
            gain_counts[gaps[e]] += 1
            assert total == max(0, 4-gaps[e])
    assert sum(gain_counts.values()) == comb(n, 2)*2**comb(n, 2)
    if n == 4 and not changes:
        assert {0, 2, 4} <= gain_counts.keys()
    for b, (y, positive) in winners.items():
        for e in positive:
            reversed_b = b[:e]+(-b[e],)+b[e+1:]
            assert winners[reversed_b][0][e] == -b[e]


@pytest.mark.parametrize("s", [-1, 1])
@pytest.mark.parametrize("pattern", [0, 1, 2])
def test_mixed_probabilities_switch_charge(s, pattern):
    n = 4
    q = F(1, 5)
    ps = ([q, 1-q, F(1, 2)]*2)[pattern:] + ([q, 1-q, F(1, 2)]*2)[:pattern]
    means = [2*p-1 for p in ps]
    changes = ((s, 1, 2), (-1, 3, 0))[:pattern]
    gain = bound = switch_sum = 0
    for b in signs(len(ps)):
        w = prod(p if z > 0 else 1-p for p, z in zip(ps, b, strict=True))
        f = scores(n, s, b, changes)
        x = max(f, key=f.get)
        y = tuple(s*v for v in products(x))
        centered = tuple(z-m for z, m in zip(b, means, strict=True))
        bound += w*max(abs(dot(centered, products(z))) for z in cube(n))
        gain += w*dot(centered, y)
        for e, (i, j) in enumerate(edges(n)):
            if b[e] == y[e] and any(f[x]-u < 4 and z[i]*z[j] != x[i]*x[j]
                                    for z, u in f.items()):
                switch_sum += 4*q*(1-q)*w
    assert switch_sum <= gain <= bound


@pytest.mark.parametrize("n", [3, 4])
def test_both_orientations_and_fresh_rows(n):
    for b in signs(comb(n, 2)):
        u = {x: dot(b, products(x)) for x in cube(n)}
        base = {s: max(s*v for v in u.values()) for s in (-1, 1)}
        for a in cube(n):
            joint = max(abs(u[x]+w*dot(a, x)) for x in u for w in (-1, 1))
            new = {s: max(s*v+abs(dot(a, x)) for x, v in u.items()) for s in (-1, 1)}
            assert max(new.values()) == joint
            assert 0 <= joint-max(base.values()) <= sum(new.values())-sum(base.values())


@pytest.mark.parametrize("n,t", [(2, 1), (2, 2), (3, 2)])
def test_averaging_new_template_edges(n, t):
    q = F(1, 4)
    k = n*t+comb(t, 2)
    # Trace a nontrivial product channel for every possible output row/block.
    for target in cube(k):
        den = 4**k
        numerator = sum(3**(k-hamming(a, target)) for a in cube(k))
        assert F(numerator, den*2**k) == F(1, 2**k)
    for j in range(t):
        v = n*(n-1)*q*(1-q)+(n*j+comb(j, 2))*F(1, 2)
        assert v <= n*n*q+2*n*j
