"""Exact small checks of diagonal comparisons. No test assumes oscillation."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb

import pytest


def complete(n, neg=()):
    edges = set(neg)
    return [[0 if i == j else (-1 if tuple(sorted((i, j))) in edges else 1)
             for j in range(n)] for i in range(n)]


def phi(a):
    n = len(a)
    return max(abs(sum(a[i][j]*x[i]*x[j] for i, j in combinations(range(n), 2)))
               for x in product((-1, 1), repeat=n))


def psd(a):
    """Exact symmetric elimination, including singular pivots."""
    if not a:
        return True
    pivot = a[0][0]
    if pivot < 0:
        return False
    if pivot == 0:
        return not any(a[0]) and psd([row[1:] for row in a[1:]])
    return psd([[pivot*z-row[0]*y for y, z in zip(a[0][1:], row[1:], strict=True)]
                for row in a[1:]])


def dominates(a, d):
    n = len(a)
    assert n == len(d)
    assert all(a[i][j] == a[j][i] for i in range(n) for j in range(n))
    return all(psd([[(d[i] if i == j else 0)+s*a[i][j] for j in range(n)]
                    for i in range(n)]) for s in (-1, 1))


def check_dual(a, d, x, y):
    n = len(a)
    assert dominates(a, d)
    for z in x, y:
        assert all(z[i][j] == z[j][i] for i in range(n) for j in range(n))
        assert psd(z)
    assert all(x[i][i]+y[i][i] == 1 for i in range(n))
    assert sum(a[i][j]*(x[i][j]-y[i][j]) for i in range(n) for j in range(n)) == sum(d)
    assert 2*phi(a) <= sum(d) < 8*phi(a)
    for i in range(n):
        assert d[i] >= sum(F(1, d[j]) for j in range(n) if j != i)
        assert d[i]*sum(d) >= (n-1)**2


@pytest.mark.parametrize("n", range(6, 13))
def test_nonconstant_optimal_diagonal(n):
    a = complete(n, [(0, 1)])
    d = [n-3]*2 + [n-1]*(n-2)
    check_dual(a, d, [[1]*n]*n, [[0]*n]*n)
    assert 2*phi(a) == sum(d) == n*(n-1)-4


def test_both_orientations_in_dual():
    # Compression to the two constant groups is H with H^2 = 25 I.
    h = [[-3, 4], [4, 3]]
    a = complete(8, combinations(range(4), 2))
    x, y = ([[F(5*(i//4 == j//4)+s*h[i//4][j//4], 10) for j in range(8)]
             for i in range(8)] for s in (1, -1))
    check_dual(a, [5]*8, x, y)
    assert 2*phi(a) == 32 < 40


def restore(a, d, r, bit=0):
    origins = [i for i, count in enumerate(r) for _ in range(count)]
    k = len(origins)
    base = [[a[i][j] for j in origins] for i in origins]
    b = [row[:] for row in base]
    for l, (i, j) in enumerate(combinations(range(k), 2)):
        if not b[i][j]:
            b[i][j] = b[j][i] = 1-2*((l+bit) % 2)
        elif (l+bit) % 5 == 0:
            b[i][j] = b[j][i] = -b[i][j]
    error = [[b[i][j]-base[i][j] for j in range(k)] for i in range(k)]
    cost = [sum(map(abs, row)) for row in error]
    lifted = [r[i]*d[i] for i in origins]
    cert = [u+v for u, v in zip(lifted, cost, strict=True)]
    assert dominates(base, lifted) and dominates(error, cost)
    assert dominates(b, cert)
    assert sum(cert) == sum(c*c*w for c, w in zip(r, d, strict=True))+sum(cost)
    assert 2*phi(b) <= sum(cert)
    return b, cert


@pytest.mark.parametrize("r", [
    (0, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0), (1, 0, 1, 1, 0, 1),
    (2, 1, 1, 1, 1, 1), (1, 2, 1, 1, 2, 1), (0, 3, 1, 1, 1, 0),
    (4, 0, 2, 0, 3, 0), (1, 1, 1, 1, 1, 1),
])
def test_mixed_copy_delete_and_edit(r):
    for bit in range(5):
        restore(complete(6, [(0, 1)]), [3, 3, 5, 5, 5, 5], r, bit)


def test_copy_cost_really_can_be_quadratic():
    # Before the missing edges are filled, the lift of K2 is K_{3,3}.
    a = [[int(i//3 != j//3) for j in range(6)] for i in range(6)]
    assert 2*phi(a) == 18 and dominates(a, [3]*6)
    assert not dominates(a, [1]*6)


@pytest.mark.parametrize("k", range(5))
def test_finite_support_and_edit_price(k):
    # Toy support on orders 0..4 with rational weights, not the asymptotic law.
    # P(2) = 5/4 exactly. The floor (1+2 lambda_k) Phi proves support.
    lam = [F(1, 8), F(1, 8), F(1, 8), F(1, 9), F(1, 10)]
    price, curve = F(3, 2), F(1, 16)
    target = price*(k-2)+curve*(k-2)**2
    edges = tuple(combinations(range(k), 2))
    for signs in product((-1, 1), repeat=len(edges)):
        b = complete(k, [e for e, s in zip(edges, signs, strict=True) if s < 0])
        value = phi(b)
        assert (1+2*lam[k])*value >= F(5, 4)+target
        for j in range(k+1):
            # All two-group multiplicities, with arbitrary signs after copying.
            error = sum(abs(b[u][v]-int((u < j) != (v < j))) for u, v in edges)
            trace = j*j+(k-j)**2+2*error
            assert value-1 >= target+2*lam[2]-lam[k]*trace


@pytest.mark.parametrize("h", [1, 2, 3])
def test_parity_and_flip_charge(h):
    a = complete(6)
    for flips in combinations(combinations(range(6), 2), h):
        b = complete(6, flips)
        change = [[v-u for u, v in zip(ra, rb, strict=True)]
                  for ra, rb in zip(a, b, strict=True)]
        diag = [sum(map(abs, row)) for row in change]
        assert sum(diag) == 4*h and dominates(change, diag)
        assert phi(b) % 2 == comb(6, 2) % 2
        assert abs(phi(b)-phi(a)) <= 2*h
