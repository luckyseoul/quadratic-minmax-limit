"""Finite checks of the sparse row comparison and independent jump coupling."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import exp, floor, log
from random import Random

import pytest


def test_packing_and_martingale_constants():
    r = 2**22
    assert 1-F(2, r) >= F(99, 100)
    assert 2*F(99, 100)*F(3, 4) >= F(7, 5)
    assert F(5, 4)/F(7, 5) == F(25, 28)
    assert 2-2*r*(F(7, 32)-F(1, 10))**2 <= -1
    assert F(2*r, 5*64) >= 80 and F(2*r, 5*256) >= 80**2
    assert F(2, 25)*(80*F(3, 28))**2 > 5
    for k in range(1, 120):
        assert log(floor(exp(k))) >= k/2


@pytest.mark.parametrize("p", [F(1), F(1, 2), F(1, 7), F(1, 1000)])
@pytest.mark.parametrize("sign", [-1, 1])
def test_two_row_domination(p, sign):
    c = F(5, 4)
    q = p**2/4
    law = {-1: p/2, 1: p/2, 0: 1-p}
    mass = {True: 0, False: 0}
    total = mass.copy()
    y = []
    for i, j in product(law, repeat=2):
        prob = law[i]*law[j]
        hit = (i == j == sign)
        v = c*(i+j)
        y.append((v, prob))
        mass[hit] += prob
        total[hit] += prob*v
    assert mass[True] == q and mass[False] == 1-q
    z = {True: 2*sign*(1-q), False: -2*sign*q}
    for event in mass:
        assert total[event]/mass[event] == c*z[event]/(1-q)
    # Piecewise linear stop-loss transforms agree at infinity, so
    # checking the union of the breakpoints tests every threshold.
    values = [(F(9, 8)*z[e], mass[e]) for e in mass]
    for t, _ in y+values:
        assert sum(max(0, x-t)*w for x, w in values) <= sum(max(0, x-t)*w for x, w in y)


@pytest.mark.parametrize("m", [8, 10, 16])
@pytest.mark.parametrize("seed", [2, 3, 5])
def test_ball_comparison(m, seed):
    rng = Random(seed)
    row = []
    for k in range(m//8+1):
        for flips in combinations(range(m), k):
            x = tuple(1-2*(j in flips) for j in range(m))
            row.append((x, F(rng.randrange(-4, 4), 3)))
    for i in range(m):
        direct = sum(max(v+F(7, 5)*s*x[i] for x, v in row) for s in (-1, 1))
        via_pair = sum(max(v+F(99, 50)*s*x[i]*x[j] for x, v in row)
                       for s in (-1, 1) for j in range(m))
        assert direct*m <= via_pair


@pytest.mark.parametrize("m,k", [(4, 2), (6, 3), (7, 3)])
def test_support_coupling(m, k):
    # Enumerate completions after each of two alternative first indices.
    for i, j in combinations(range(m), 2):
        tails = permutations([x for x in range(m) if x != i], k-1)
        swapped = set()
        for tail in tails:
            other = tuple(i if x == j else x for x in tail)
            swapped.add(other)
            for sign in (-1, 1):
                v = [int(x == i)-sign*int(x == j)+int(x in tail)-int(x in other)
                     for x in range(m)]
                assert sum(map(abs, v)) <= 4
        assert swapped == set(permutations([x for x in range(m) if x != j], k-1))


@pytest.mark.parametrize("seed", range(5))
def test_field_comparison(seed):
    rng = Random(seed)
    n = 5
    w = [F(rng.randint(-8, 8), 4) for _ in range(n)]
    z = [F(rng.randint(-10, 10), 4) for _ in range(n)]
    b = [(i, j, rng.choice((-1, 1))) for i, j in combinations(range(n), 2)]
    def calc(t, even):
        for x in product((-1, 1), repeat=n):
            slope = sum(a*u for a, u in zip(x, z, strict=True))
            v = sum(a*u for a, u in zip(x, w, strict=True))
            yield sum(c*x[i]*x[j] for i, j, c in b)+(abs(v) if even else v)+t*slope, slope
    assert max(calc(0, True))[0] == max(calc(0, False))[0]
    f, slope = max(calc(1, False))
    assert slope <= 8*(max(calc(F(9, 8), False))[0]-f)
    assert max(calc(1, True))[0] >= f
