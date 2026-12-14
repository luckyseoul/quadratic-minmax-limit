"""Finite rational checks of the constrained rounding and packing estimates."""

from fractions import Fraction as F
from itertools import combinations, product

import pytest


@pytest.mark.parametrize("n", range(2, 12))
def test_center_compression_and_edge_difference(n):
    # Check every spin for one center in each dimension. Signs of the
    # center could be switched away without changing these identities.
    z = tuple(1 if i % 3 == 0 else -1 for i in range(n))
    edges = list(combinations(range(n), 2))
    for x in product((-1, 1), repeat=n):
        overlap = sum(a*b for a, b in zip(x, z))
        w = [n*a-overlap*b for a, b in zip(x, z)]
        j = (n-abs(overlap))//2
        assert sum(a*a for a in w) == 4*j*(n-j)*n
        assert max(map(abs, w)) <= 2*n
        assert 2*sum((w[i]*w[k])**2 for i, k in edges) == (
            sum(a*a for a in w)**2 - sum(a**4 for a in w)
        )
        assert sum((x[i]*x[k]-z[i]*z[k])**2 for i, k in edges) == 4*j*(n-j)


def test_linear_constraints_and_rectangular_terms():
    # A symmetric zero-diagonal displacement with two independent null
    # vectors given by indicators of disjoint pairs and zero elsewhere.
    null = [(1, 1, 0, 0, 0), (0, 0, 1, 1, 0)]
    z = [[0, 0, 1, -1, -3], [0, 0, -1, 1, 3], [1, -1, 0, 0, 2],
         [-1, 1, 0, 0, -2], [-3, 3, 2, -2, 0]]
    assert z == [list(col) for col in zip(*z)]
    assert all(z[i][i] == 0 for i in range(5))

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def energy(x):
        return sum(x[i]*dot(z[i], x) for i in range(len(x)))

    assert all(dot(v, row) == 0 for v in null for row in z)
    for x in product((-1, 1), repeat=5):
        y = tuple(sum(F(dot(x, v), 2)*v[i] for v in null) for i in range(5))
        residual = tuple(a-b for a, b in zip(x, y))
        assert energy(x) == energy(residual)
        for new in product((-1, 1), repeat=3):
            h = [dot(row[:3], new) for row in z]
            assert dot(x, h) == dot(residual, h)
            assert sum((a*b)**2 for a in residual for b in new) == (
                len(new)*dot(residual, residual)
            )


def test_potential_second_derivative():
    # A single summand is a product of positive affine factors to power
    # 1/kappa. Work with its second derivative divided by its value.
    for k in [F(15, 14), F(2), F(3)]:
        for g in product((F(-1, 2), F(0), F(2, 3)), repeat=4):
            v = (1, -2, 3, 4)
            h = [a*b for a, b in zip(g, v)]
            diag = sum(t*t for t in h)
            mixed = sum(h[i]*h[j] for i, j in combinations(range(4), 2))
            product_rule = (1/k)*(1/k-1)*diag + 2*mixed/(k*k)
            assert product_rule*k*k == sum(h)**2-k*diag


def test_penalizing_a_center_preserves_all_collective_bounds():
    n = 7
    spins = list(product((-1, 1), repeat=n))
    score = {x: abs(sum((-1)**(i*j+i+j+(j-i == 3))*x[i]*x[j]
                        for i, j in combinations(range(n), 2))) for x in spins}

    def distance(x, y):
        j = sum(a != b for a, b in zip(x, y))
        return min(j, n-j)

    for cost in (1, 3, 5, 9):
        for x in spins:
            y = max(spins, key=lambda z: score[z]-cost*distance(x, z))
            assert cost*distance(x, y) <= score[y]-score[x]
            assert all(score[z]-score[y] <= cost*distance(y, z) for z in spins)


def test_margins():
    floor = F(31, 100)
    assert floor - (2 + F(16, 3))/100 > F(1, 5)
    assert F(1, 3200) > F(8, 100**3)
    assert F(1, 576) > F(8, 500**2)
    assert F(1, 4) < floor - F(20+29, 1000) - F(4, 10000)
    assert F(20, 1000)**2 >= 2*F(2, 10000)
    assert F(29, 1000)**2 > 4*F(2, 10000)
    assert (8**2)*8 < 24**2
    k = F(15, 14)
    assert 2*k*F(7, 4) == F(15, 4)
    assert 2*k/(k-1) < (9-8*k/3)**2
    assert (F(7, 4)-F(3, 2))*floor > F(9, 1000)
