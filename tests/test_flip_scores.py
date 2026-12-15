"""Exact checks of the two-spin identities and the two-temperature objective."""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod

import pytest


def spins(n):
    return product((-1, 1), repeat=n)


def cosh(e):
    # Argument is exp(h), not h.
    return (e + 1 / e) / 2


def sinh(e):
    return (e - 1 / e) / 2


def tanh(e):
    return (e - 1 / e) / (e + 1 / e)


@pytest.mark.parametrize("q", [F(1), F(11, 10), F(19, 20), F(2), F(1, 3)])
def test_clipped_joint_scores(q):
    # Independent four-state evaluation with q=exp(J_12).
    for u, v, cap in product((F(1), F(2), F(1, 5)), (F(3, 2), F(1, 9)),
                             (F(1), F(5, 4), F(4))):
        def g(e):
            return min(cosh(e), cap)

        mass = yy = ff = y = y2 = g2 = F(0)
        for x1, x2 in spins(2):
            weight = u**x1 * v**x2 * q**(x1*x2) / 4
            a = u * q**x2
            b = v * q**x1
            y1 = x1 * a**(-x1) * g(a)
            y2_spin = x2 * b**(-x2) * g(b)
            mass += weight
            yy += weight * y1 * y2_spin
            ff += weight * g(a) * g(b) / (cosh(a)*cosh(b))
            y += weight * y1
            y2 += weight * y1**2
            g2 += weight * g(a)**2
        assert y == 0 and y2 == g2
        plus = [g(u*q), g(v*q)]
        minus = [g(u/q), g(v/q)]
        delta = prod((a - b) / 2 for a, b in zip(plus, minus))
        mean = prod((a + b) / 2 for a, b in zip(plus, minus))
        assert yy == cosh(q) * delta - sinh(q) * mean
        # 1-1/m <= |log q| <= m-1. Enclose both endpoint errors.
        m = max(q, 1 / q)
        for r in (1 - 1 / m, m - 1):
            assert abs(yy + (1 if q >= 1 else -1)*r*ff) <= (
                12 * m**4 * (1 - 1 / m)**2 * mass
            )


def partition(n, field, edge, removed):
    remaining = [i for i in range(n) if i not in removed]
    return sum(prod(field[i]**x[i] for i in remaining)
               * prod(edge[i, j]**(x[i]*x[j]) for i, j in combinations(remaining, 2))
               for x in spins(n)) / F(2**n)


def assert_positive_definite(matrix):
    # Exact elimination. Every division here is rational.
    assert matrix == [list(row) for row in zip(*matrix)]
    while matrix:
        pivot = matrix[0][0]
        assert isinstance(pivot, F) and pivot > 0
        matrix = [[a - b * row[0] / pivot for a, b in zip(row[1:], matrix[0][1:])]
                  for row in matrix[1:]]


@pytest.mark.parametrize("n", [2, 3, 4, 5, 6])
@pytest.mark.parametrize("field_on", [True, False])
def test_all_pairs_in_one_law(n, field_on):
    field = [F(20, 19)**((i % 3 - 1) if field_on else 0) for i in range(n)]
    weights = {(i, j): F(21, 20)**(((i + 3)*(j + 1) % 5) - 2)
               for i, j in combinations(range(n), 2)}
    smallest = F(1)
    for s in (-1, 1):
        edge = {ij: z**s for ij, z in weights.items()}
        z = partition(n, field, edge, ())
        w = [partition(n, field, edge, (i,))/z for i in range(n)]
        smallest = min(smallest, *w)
        ew = [F(0)]*n
        ey = [F(0)]*n
        xy = [[F(0)]*n for _ in range(n)]
        ww = [[F(0)]*n for _ in range(n)]
        yy = [[F(0)]*n for _ in range(n)]
        for x in spins(n):
            p = (prod(field[i]**x[i] for i in range(n))
                 * prod(a**(x[i]*x[j]) for (i, j), a in edge.items())) / (z*2**n)
            sign_flip = []
            for i in range(n):
                h = field[i] * prod(edge[min(i, j), max(i, j)]**x[j]
                                    for j in range(n) if j != i)
                sign_flip.append(h**(-x[i]))
                ew[i] += p*sign_flip[i]
                ey[i] += p*x[i]*sign_flip[i]
            for i, j in product(range(n), repeat=2):
                xy[i][j] += p*x[i]*x[j]*sign_flip[j]
                ww[i][j] += p*sign_flip[i]*sign_flip[j]
                yy[i][j] += p*x[i]*x[j]*sign_flip[i]*sign_flip[j]
        assert ew == w and not any(ey)
        for i, j in product(range(n), repeat=2):
            assert xy[i][j] == (w[i] if i == j else 0)
            if i == j:
                assert ww[i][j] == yy[i][j] == 1
                continue
            e = edge[min(i, j), max(i, j)]
            pair = partition(n, field, edge, (i, j))/z
            assert isinstance(pair, F)
            assert ww[i][j] == cosh(e)*pair
            assert yy[i][j] == -tanh(e)*ww[i][j] == -sinh(e)*pair
    assert 2*smallest**2 > 1
    for s in (-1, 1):
        assert_positive_definite([
            [F(1) if i == j else s*(2*smallest**2 - 1)*tanh(weights[min(i, j), max(i, j)])
             for j in range(n)] for i in range(n)
        ])


@pytest.mark.parametrize("c,r", [(2, 2), (2, 8), (3, 3), (1, 8)])
def test_shared_signing_row_bound(c, r):
    # M_ij = a_ij * r*c * log(q), so exp(b*M_ij) = q**a_ij.
    q = F(128, 127)
    n = 4
    pairs = list(combinations(range(n), 2))
    powers = [1, 2, 1, 2, 1, 1]
    d = r*c**2
    assert (n - 1) * (max(powers)*r*c*(q - 1))**2 <= 1
    states = list(spins(n))

    def table(signs):
        edge = [z*w for z, w in zip(signs, powers)]
        scores = [sum(e*x[i]*x[j] for e, (i, j) in zip(edge, pairs)) for x in states]
        norms = {}
        row_means = {}
        for t in (1, -1, d, -d):
            weights = [q**(t*y) for y in scores]
            norms[t] = sum(weights) / len(states)
            row_means[t] = [
                sum(p*sum(e*x[i]*x[j] for e, (i, j) in zip(edge, pairs) if k in (i, j))
                    for x, p in zip(states, weights)) / sum(weights)
                for k in range(n)
            ]
        cold = (norms[d] + norms[-d])/2
        warm = norms[1]*norms[-1]
        obj = cold**2 * warm**(r*c)
        radius = max(map(abs, scores))
        assert q**(2*d*radius) <= obj*2**(2*n)
        assert obj <= q**(2*(d+r*c)*radius)
        return obj, norms, row_means

    data = {s: table(s) for s in spins(len(pairs))}
    checked = 0
    for s, (obj, norms, row) in data.items():
        if any(data[s[:i] + (-s[i],) + s[i+1:]][0] < obj for i in range(len(s))):
            continue
        checked += 1
        for k in range(n):
            host = sum(w*w for w, e in zip(powers, pairs) if k in e)
            cold = d * (norms[d]*row[d][k] - norms[-d]*row[-d][k]) / (norms[d]+norms[-d])
            warm = (row[1][k] - row[-1][k]) / 2
            assert cold >= 0 and warm >= 0
            # Lower bound 2*atanh(z) >= 2*(z+z**3/3) for log(q).
            z = (q-1)/(q+1)
            assert cold + r*c*warm <= (d*d + r*c)*host*2*(z+z**3/3)
    assert checked > 0
