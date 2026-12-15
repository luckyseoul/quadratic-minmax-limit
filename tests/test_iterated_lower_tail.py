"""Finite identities in NOTE_2026-12-15_ITERATED_LOWER_TAIL.

These small examples do not check a uniform limit or a tail exponent.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import isqrt, prod

import pytest


def atan_terms(n, count):
    return sum(Q((-1)**j, (2*j + 1) * n**(2*j + 1)) for j in range(count))


def test_pi_bound():
    # (5+i)^4 (239-i) has argument pi/4.  The relevant difference of
    # angles lies between zero and 4/5, so no period can intervene.
    a, b = 1, 0
    for x, y in [(5, 1)] * 4 + [(239, -1)]:
        a, b = a*x - b*y, b*x + a*y
    assert a == b > 0
    assert 16*atan_terms(5, 5) - 4*atan_terms(239, 2) < Q(355, 113)


def test_split_integral_certificate():
    def p(j, a):
        return prod((a + i) / (i + 1) for i in range(j))

    a, b = Q('0.70710678'), Q('0.59460355')
    assert 0 < a**2 < Q(1, 2) and 0 < b**4 < Q(1, 8)
    lower = sum((a*p(j, Q(1, 4))/(j + Q(1, 2)) +
                 b*p(j, Q(1, 2))/(j + Q(3, 4)))/2**j
                for j in range(16)) / Q(355, 113)
    assert lower > Q('0.76275')
    assert (2*Q('0.76275'))**2 > 2


def edge(i, j):
    return (min(i, j), max(i, j))


K5 = tuple(combinations(range(5), 2))
BIP = tuple(product(range(4), range(4, 8)))
IRREG = tuple(combinations(range(4), 2)) + tuple((i, i+4) for i in range(4))


def updates(round_number, z, nonlinear):
    # The third update is the sum of two orthogonal Hermite products,
    # each of squared norm two.  Their sum divided by two has norm one.
    if nonlinear and round_number == 3:
        a, b = z[:2]
        return ((a*a - 1)*b + (b*b - 1)*a)/2
    return z[round_number - 1]


def recursion(signs, seeds, nonlinear, disabled=None):
    nbrs = [[] for _ in seeds]
    for i, j in signs:
        nbrs[i].append(j)
        nbrs[j].append(i)
    scale = [isqrt(len(row)) for row in nbrs]
    assert all(s*s == len(row) > 0 for s, row in zip(scale, nbrs))

    @cache
    def z(i, excluded, r):
        if r == 0:
            return (seeds[i],)
        value = sum((signs[edge(i, a)] *
                     updates(r, z(a, i, r-1), nonlinear)
                     for a in nbrs[i] if a != excluded and edge(i, a) != disabled),
                    start=Q(0))
        return z(i, excluded, r-1) + (value/scale[i],)

    return z, scale


@pytest.mark.parametrize("edges", [K5, BIP, IRREG], ids=["K5", "bipartite", "irregular"])
@pytest.mark.parametrize("nonlinear", [False, True])
def test_full_excluded_and_disabled(edges, nonlinear):
    signs = {e: (-1)**(j*(j+1)//2) for j, e in enumerate(edges)}
    seeds = [Q(2*i - 5, 3) for i in range(1 + max(max(e) for e in edges))]
    z, scale = recursion(signs, seeds, nonlinear)
    for e in edges:
        zero, same = recursion(signs, seeds, nonlinear, disabled=e)
        assert scale == same
        for i, j in (e, e[::-1]):
            full, omit = z(i, None, 4), z(i, j, 4)
            assert omit[:3] == zero(i, None, 4)[:3]
            assert zero(i, j, 4) == zero(i, None, 4)
            for r in range(1, 5):
                rhs = signs[e] * updates(r, z(j, i, r-1), nonlinear)
                assert scale[i]*(full[r] - omit[r]) == rhs


@pytest.mark.parametrize("edges", [K5, BIP, IRREG], ids=["K5", "bipartite", "irregular"])
def test_switching_acts_at_root_only(edges):
    signs = {e: (-1)**(j//3) for j, e in enumerate(edges)}
    seeds = [Q(i - 2, 3) for i in range(1 + max(max(e) for e in edges))]
    z, _ = recursion(signs, seeds, True)
    for k in range(len(seeds)):
        switched = {e: (-a if k in e else a) for e, a in signs.items()}
        xi = seeds.copy()
        xi[k] = -xi[k]
        other, _ = recursion(switched, xi, True)
        for i in range(len(seeds)):
            factor = -1 if i == k else 1
            assert other(i, None, 4) == tuple(factor*v for v in z(i, None, 4))


def test_first_return_requires_triangle():
    # With three linear updates, every surviving walk must be i-a-j-i.
    square_sum = Q(0)
    for values in product((-1, 1), repeat=len(K5)):
        signs = dict(zip(K5, values))
        seeds = [Q(i+1) for i in range(5)]
        z, _ = recursion(signs, seeds, False)
        zero, _ = recursion(signs, seeds, False, disabled=(0, 1))
        diff = z(0, 1, 3)[3] - zero(0, None, 3)[3]
        tri = sum(signs[0, a]*signs[1, a]*signs[0, 1] for a in (2, 3, 4))
        assert diff == tri*seeds[0]/8
        square_sum += diff**2
    assert square_sum / 2**len(K5) == Q(3, 4**3)


@pytest.mark.parametrize("n", [2, 3, 4, 5])
def test_derivative_fourth_trace_at_one_round(n):
    # W is the vertical stack of I and J/sqrt(d).  Work with d W^T W.
    d = n - 1
    edges = list(combinations(range(n), 2))
    total = 0
    for values in product((-1, 1), repeat=len(edges)):
        signs = dict(zip(edges, values))
        for i, j in product(range(n), repeat=2):
            gram = d*(i == j) + sum(signs[edge(a, i)]*signs[edge(a, j)]
                                     for a in range(n) if a != i and a != j)
            total += gram**2
    assert Q(total, d*d*2**len(edges)) == 4*n + Q(n*(n-2), n-1)


@pytest.mark.parametrize("m", [1, 2, 3])
def test_cross_score_survives_all_interiors(m):
    states = list(product((-1, 1), repeat=m))
    for signs in product((-1, 1), repeat=m*m):
        scores = [sum(x[i]*signs[i*m+j]*y[j] for i, j in product(range(m), repeat=2))
                  for x, y in product(states, repeat=2)]
        best = max(scores)
        assert best == max(map(abs, scores))
        bound = m*(m-1)
        for inside in range(-bound, bound+1, 2):
            assert max(abs(inside+best), abs(inside-best)) == abs(inside)+best
