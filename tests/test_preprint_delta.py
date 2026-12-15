"""Finite exact checks for the linear readings in the family 385 scan."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


def form(edges, x):
    return sum(a * x[i] * x[j]
               for a, (i, j) in zip(edges, combinations(range(len(x)), 2), strict=True))


def dot(a, b):
    return sum(r*s for r, s in zip(a, b, strict=True))


def det(rows):
    n = len(rows)
    return sum((-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2))
               * prod(row[j] for row, j in zip(rows, p, strict=True))
               for p in permutations(range(n)))


def basis_excess(u, f, h, penalty):
    # Maximize over full bases, independently of the formula with minors.
    k = len(h)
    identity = tuple(tuple(int(i == j) for j in range(k)) for i in range(k))
    rows = u + identity
    heights = f + h
    scores = []
    for basis in combinations(range(len(rows)), k):
        volume = abs(det([rows[i] for i in basis]))
        if volume:
            v2 = (volume & -volume).bit_length()-1
            scores.append(sum(heights[i] for i in basis)-v2*penalty)
    return max(scores)-sum(h)


@pytest.mark.parametrize("k", (1, 2, 3, 4))
def test_pair_profiles(k):
    # Column switching normalizes the first row. Include a nonconstant flip.
    for pattern in signs(k):
        u = ((1,)*k, pattern)
        flipped = tuple(tuple(a*(-1)**j for j, a in enumerate(row)) for row in u)
        for f, h, penalty in [((1, 2), tuple(range(k)), F(1, 3)),
                              ((3, 3), (0,)*k, F(5, 2)),
                              ((0, 1), (2,)*k, F(0))]:
            scores = [0, max(f)-min(h)]
            scores.extend(sum(f)-h[i]-h[j]-penalty
                          for i, j in combinations(range(k), 2)
                          if pattern[i] != pattern[j])
            for rows in (u, flipped):
                assert basis_excess(rows, f, h, penalty) == max(scores)
        for i, j in combinations(range(k), 2):
            h = tuple(0 if c in (i, j) else 9 for c in range(k))
            assert (basis_excess(u, (3, 3), h, 2) > 3) == (pattern[i] != pattern[j])


def energies(b, c, u, z):
    for x in signs(len(z)):
        zx = tuple(a*v for a, v in zip(x, z, strict=True))
        fields = [dot(row, zx) for row in u]
        for y in signs(len(u)):
            yield form(b, x) + form(c, y) + dot(y, fields)


def test_five_vertex_witness():
    u = ((-1, 1, 1), (-1, -1, 1))
    for z, value in [((1, 1, 1), 4), ((-1, 1, 1), 8)]:
        assert max(map(abs, energies((1, 1, 1), (1,), u, z))) == value
        for i, j in combinations(range(3), 2):
            assert abs(det([[z[i]*r[i], z[j]*r[j]] for r in u])) == (
                2 if 1 in (i, j) else 0)


def cosh_power(q, e):
    # q = exp(beta) is rational.
    return (q**e + q**(-e))/2


@pytest.mark.parametrize("t", (1, 2, 3, 4))
@pytest.mark.parametrize("q", (F(11, 10), F(2)))
def test_partial_column_pressure_and_norm(t, q):
    k = 3
    b = (-1, 1, 1)
    c = (1, -1, -1, 1, 1, -1)[:comb(t, 2)]
    u = ((-1, 1, 1), (-1, -1, 1), (1, 1, 1), (1, -1, 1))[:t]
    z_base = sum(cosh_power(q, form(b, x)) for x in signs(k)) / 2**k
    scores = {z: tuple(energies(b, c, u, z)) for z in signs(k)}
    ratios = {z: sum(cosh_power(q, v) for v in values) / (2**(k+t)*z_base)
              for z, values in scores.items()}
    actual = max(abs(v) for values in scores.values() for v in values)
    predicted = max(abs(form(b, x)+form(c, y))
                    + sum(abs(dot(column, y)) for column in zip(*u))
                    for x in signs(k) for y in signs(t))
    assert actual == predicted
    walk = F(sum(abs(sum(y)) for y in signs(t)), 2**t)
    factor = prod(cosh_power(q, sum(y)) for y in signs(t))
    for fixed in product((-1, 0, 1), repeat=k):
        zs = [z for z in ratios if all(not a or a == v
                                       for a, v in zip(fixed, z, strict=True))]
        m = fixed.count(0)
        # Exponentiate the logarithmic bound and clear the mean over y.
        mean = sum(ratios[z] for z in zs) / len(zs)
        assert isinstance(mean, F)
        assert mean**(2**t) >= factor**m
        assert max(abs(v) for z in zs for v in scores[z]) >= (
            max(abs(form(b, x)) for x in signs(k)) + m*walk)


@pytest.mark.parametrize("n", (3, 4, 5))
def test_mixed_determinants_recover_switching_orbit(n):
    # A canonical representative has a positive first star and first triangle.
    edges = list(combinations(range(n), 2))
    seen = {}
    for values in signs(len(edges)):
        a = [[0]*n for _ in range(n)]
        for (i, j), value in zip(edges, values, strict=True):
            a[i][j] = a[j][i] = value
        signature = []
        for i, j in edges:
            for k, l in combinations(sorted(set(range(n)) - {i, j}), 2):
                v = abs(det(((a[i][k], a[i][l]), (a[j][k], a[j][l]))))
                assert 1-v == prod(a[i][r]*a[j][r]*a[i][j] for r in (k, l))
                signature.append(v)
        triangle = tuple(a[0][i]*a[i][j]*a[0][j] for i, j in edges if i)
        canonical = tuple(v*triangle[0] for v in triangle)
        assert seen.setdefault(tuple(signature), canonical) == canonical
    assert len(seen) == 2**(comb(n-1, 2)-1)


def test_walk_and_separation_constants():
    for t in range(1, 13):
        j = t//2
        assert F(sum(abs(sum(y)) for y in signs(t)), 2**t) == F(t*comb(2*j, j), 4**j)
    assert F(13, 40)**2 * F(4, 5)**3 > F(232, 1000)**2
    assert F(4, 5)**2 * F(7, 55) > F(285, 1000)**2
