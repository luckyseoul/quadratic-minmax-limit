"""Finite algebra for the count, smoothing, and two-row arguments.

All weights in the resampling tests are rational. The tests do not
assume a numerical value of the limit or an asymptotic constant.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache
from itertools import combinations, product
from math import comb, exp, isclose, log, prod, sqrt

import pytest


@cache
def edges(n):
    return tuple(combinations(range(n), 2))


@cache
def spins(n):
    return tuple(product((-1, 1), repeat=n))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def products(x):
    return tuple(x[i]*x[j] for i, j in edges(len(x)))


def change(a, e):
    return a[:e]+(-a[e],)+a[e+1:]


def shattered(n, family):
    return [u for k in range(n+1) for u in combinations(range(n), k)
            if len({tuple(x[i] for i in u) for x in family}) == 2**k]


def test_shattered_subsets_dominate():
    for mask in range(1 << len(spins(3))):
        family = [x for i, x in enumerate(spins(3)) if mask >> i & 1]
        assert len(family) <= len(shattered(3, family))


@pytest.mark.parametrize("n", [3, 4])
@pytest.mark.parametrize("potential", [0, 1, 2])
@pytest.mark.parametrize("gap", [0, 1, 2, 5])
def test_internal_edges(n, potential, gap):
    # Include potentials that need not be even and need not respect s.
    d = len(edges(n))
    inside = defaultdict(set)
    mean = 0
    for b in spins(d):
        scores = {(s, x): s*dot(b, products(x))+potential*(x[1]*s+x[0])
                  for x in spins(n) for s in (-1, 1)}
        high = max(scores.values())
        weight = prod(Fr(1 if i == 1 else 3, 4) for i in b)
        for s in (-1, 1):
            near = [x for x in spins(n) if scores[s, x] >= high-gap]
            mean += weight*len(near)
            groups = shattered(n, near)
            assert len(near) <= len(groups)
            for u in groups:
                outer = tuple(v for v, (i, j) in zip(b, edges(n), strict=True)
                              if i not in u or j not in u)
                inner = tuple(v for v, (i, j) in zip(b, edges(n), strict=True)
                              if i in u and j in u)
                inside[s, u, outer].add(inner)
    for (s, u, outer), variants in inside.items():
        if gap == 0:
            assert len(variants) == 1
        k = len(u)
        base = min(variants)
        for v in variants:
            c = [x-y for x, y in zip(v, base, strict=True)]
            phi = max(abs(dot(c, products(x))) for x in spins(k))
            assert phi <= 2*gap
            row_norms = sum(sqrt(sum(a*a for a, e in zip(c, edges(k), strict=True)
                                     if i in e)) for i in range(k))
            z = [sum(abs(sum(a*x[e[1] if e[0] == i else e[0]]
                             for a, e in zip(c, edges(k), strict=True) if i in e))
                     for i in range(k)) for x in spins(k)]
            assert row_norms <= sqrt(3)*sum(z)/len(z)+1e-12
            assert max(z) <= 4*phi
    if gap == 0:
        assert mean <= 2*sum(comb(n, k)*Fr(3, 4)**comb(k, 2) for k in range(n+1))


@pytest.mark.parametrize("k", [2, 3, 4, 5, 6, 7, 19, 515, 2003, 90000])
def test_probability_constants(k):
    l, r = k//2, k-k//2
    assert 6*l*r >= k*k and 3*l >= k and 2*r >= k
    assert (l/4)*sqrt(r/6) >= 2*k**1.5/100
    assert (1-log(2))/2 >= 1/8


@pytest.mark.parametrize("temperature", [0.25, 1.0, 3.0, 11.0])
def test_smoothing(temperature):
    t = temperature
    for b in spins(6):
        scores = [s*dot(b, products(x)) for x in spins(4) for s in (-1, 1)]
        high = max(scores)
        counts = Counter(high-z for z in scores)
        expected = sum(exp((z-high)/t) for z in scores)
        steps = sorted(counts)
        integral = sum(sum(c for gap, c in counts.items() if gap <= a)
                       *(exp(-a/t)-exp(-b/t))
                       for a, b in zip(steps, steps[1:]+[float("inf")], strict=True))
        assert isclose(integral, expected)
        for w in (0.2, 1.3, 4.0):
            opt = (4*w*t/3)**3
            value = lambda z: w*z**(2/3)-z/(2*t)
            assert isclose(value(opt), 16*w**3*t**2/27)
            assert all(value(z) <= value(opt)+1e-10 for z in steps)


@pytest.mark.parametrize("s", [-1, 1])
@pytest.mark.parametrize("q", [Fr(1, 2), Fr(1, 5), Fr(1, 64)])
@pytest.mark.parametrize("gap", [0, 2, 9])
def test_two_rows(s, q, gap):
    # i=0, j=1. Condition on the internal pair and on the remaining board.
    m = 3
    base = (1, -1, -1)
    t = (1, -1, 1, -1, 1, 1)
    parts = (1, -1)
    rho = 1-2*q
    potential = [s*dot(base, products(x)) for x in spins(m)]
    facts = {}
    for a in spins(2*m):
        w = prod(q if x != y else 1-q for x, y in zip(a, t, strict=True))
        facts[a] = dict(weight=w)
        for h in parts:
            row = tuple(s*(a[i]+h*a[i+m]) for i in range(m))
            center = tuple(s*rho*(t[i]+h*t[i+m]) for i in range(m))
            z = tuple(a-b for a, b in zip(row, center, strict=True))
            def response(u):
                return max((v+dot(x, u), x) for v, x in zip(potential, spins(m), strict=True))
            f, x = response(row)
            f0, x0 = response(center)
            assert f0 == max(v+abs(dot(y, center))
                             for v, y in zip(potential, spins(m), strict=True))
            f2, _ = response(tuple(c+2*d for c, d in zip(center, z, strict=True)))
            assert dot(z, x0) <= f-f0 <= dot(z, x) <= f2-f
            y = tuple(s*u for u in x)+tuple(s*h*u for u in x)
            facts[a][h] = f+s*h, y, dot(z, x)
        facts[a]["G"] = facts[a][1][0]-facts[a][-1][0]
        assert sum(x != y for x, y in zip(facts[a][1][1], facts[a][-1][1],
                                         strict=True)) == m
    assert sum(r["weight"] for r in facts.values()) == 1
    c = lambda a, i: q if a[i] == t[i] else 1-q
    clip = lambda v: max(-gap-4, min(gap+4, v))
    energy = rhs = event_energy = event_weight = cost = 0
    for a, r in facts.items():
        gen = {h: 0 for h in parts}
        rem = {h: 0 for h in parts}
        event = abs(r["G"]) <= gap
        event_weight += r["weight"]*event
        for e in range(2*m):
            u = facts[change(a, e)]
            w = r["weight"]*c(a, e)
            assert w == u["weight"]*c(change(a, e), e)
            ds = u["G"]-r["G"]
            energy += w*ds*(clip(u["G"])-clip(r["G"]))
            event_energy += w*event*ds*ds
            local = 0
            for h in parts:
                diff = u[h][0]-r[h][0]
                extra = diff+2*a[e]*r[h][1][e]
                assert 0 <= extra <= 4
                rem[h] += c(a, e)*extra
                gen[h] += c(a, e)*diff
                local += extra
            assert 16*(r[1][1][e] != r[-1][1][e]) <= 2*ds**2+8*local
        for h in parts:
            assert gen[h] == -r[h][2]+rem[h]
        rhs -= 2*r["weight"]*clip(r["G"])*(gen[1]-gen[-1])
        cost += r["weight"]*(rem[1]+rem[-1])
    assert event_energy <= energy == rhs
    assert 16*m*q*event_weight <= 2*event_energy+8*cost


@pytest.mark.parametrize("n", [3, 4, 5])
def test_common_set_for_all_edits(n):
    for a in spins(len(edges(n))):
        v = {x: abs(dot(a, products(x))) for x in spins(n) if x[0] == 1}
        high = max(v.values())
        fixed = {i for i in range(n)
                 if len({x[i] for x in v if high-v[x] <= 4}) == 1}
        anchor = max(v, key=v.get)
        for e in range(len(edges(n))):
            scores = {x: abs(dot(change(a, e), products(x))) for x in v}
            assert all(v[x] >= high-4 and all(x[i] == anchor[i] for i in fixed)
                       for x in scores if scores[x] == max(scores.values()))
