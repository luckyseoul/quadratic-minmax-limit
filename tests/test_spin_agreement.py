"""Finite checks for simultaneous agreement and resampling at the Boolean maximum."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


def dot(a, b):
    return sum(u*v for u, v in zip(a, b, strict=True))


def diff(a, b):
    return sum(u != v for u, v in zip(a, b, strict=True))


@lru_cache(None)
def edges(n):
    return tuple(combinations(range(n), 2))


@lru_cache(None)
def states(n):
    return tuple((s, x, tuple(s*x[i]*x[j] for i, j in edges(n)))
                 for s in (-1, 1) for x in signs(n))


def flip(a, i):
    return a[:i]+(-a[i],)+a[i+1:]


@lru_cache(None)
def optimize(n, b, mode):
    candidates = []
    for s, x, y in states(n):
        if mode in (-1, 1) and s != mode:
            continue
        if mode == 3 and (y[0] != -1 or x[1] < 0):
            continue
        field = 0 if mode in (-1, 0, 1) else dot(x, tuple(range(n)))+s
        candidates.append((dot(b, y)+field, s, x, y))
    return max(candidates)


@pytest.mark.parametrize("n", [4, 5])
@pytest.mark.parametrize("mode", [0, -1, 2, 3])
def test_all_contenders_switch(n, mode):
    for b in signs(comb(n, 2)):
        score, orientation, spin, winner = optimize(n, b, mode)
        contenders = []
        for s, x, y in states(n):
            if mode == -1 and s != -1:
                continue
            if mode == 3 and (y[0] != -1 or x[1] < 0):
                continue
            field = 0 if mode in (-1, 0) else dot(x, tuple(range(n)))+s
            if dot(b, y)+field >= score-3:
                contenders.append((s, x, y))
        positive = 0
        for i, z in enumerate(b):
            if z == winner[i] and any(y[i] != z for _, _, y in contenders):
                positive += 1
                assert optimize(n, flip(b, i), mode)[3][i] == -z
        if mode not in (0, -1):
            continue
        same = [x for s, x, _ in contenders if s == orientation]
        keys = [tuple(x[i]*spin[i] for x in same) for i in range(n)]
        missing = n-max(Counter(keys).values())
        assert missing*n <= 4*positive
        if len(same) < len(contenders):
            assert 8*positive >= n*(n-2)


@pytest.mark.parametrize("q", [F(1, 11), F(1, 2)])
@pytest.mark.parametrize("template", [(1,)*6, (-1, -1, 1, -1, -1, 1)])
def test_conditional_covariance(q, template):
    n = 4
    for edge, z in enumerate(template):
        for rest in signs(5):
            p = q if z < 0 else 1-q
            for mode in (-1, 0, 2, 3):
                plus = rest[:edge]+(1,)+rest[edge:]
                yp = optimize(n, plus, mode)[3][edge]
                ym = optimize(n, flip(plus, edge), mode)[3][edge]
                assert yp >= ym
                mean = (1-2*q)*z
                assert p*(1-mean)*yp+(1-p)*(-1-mean)*ym == 4*q*(1-q)*(yp != ym)


@pytest.mark.parametrize("mode", [(-1, 1), (0, 2), (2, 3)])
@pytest.mark.parametrize("gap", [0, 2, 5])
def test_generator(mode, gap):
    template = (-1, 1, 1, -1, -1, 1)
    n, q = 4, F(1, 7)
    energy = work = signed = restricted = distance = width = error = F(0)

    def clip(g):
        return max(-gap-4, min(g, gap+4))

    for b in signs(6):
        mass = prod(q if v != w else 1-q for v, w in zip(b, template, strict=True))
        z = tuple(v-(1-2*q)*w for v, w in zip(b, template, strict=True))
        width += mass*max(dot(z, y) for _, _, y in states(n))
        pair = [optimize(n, b, j) for j in mode]
        g = pair[0][0]-pair[1][0]
        close = abs(g) <= gap
        distance += mass*close*diff(pair[0][3], pair[1][3])
        for j in range(2):
            signed += mass*dot(z, pair[j][3])
        for i, v in enumerate(b):
            c = q if v == template[i] else 1-q
            assert 2*c*v == z[i]
            delta = [optimize(n, flip(b, i), j)[0]-val[0] for j, val in zip(mode, pair, strict=True)]
            res = [u+2*v*val[3][i] for u, val in zip(delta, pair, strict=True)]
            assert min(res) >= 0 and max(res) <= 4
            error += mass*c*sum(res)
            dg = delta[0]-delta[1]
            assert abs(dg) <= 4
            assert 16*(pair[0][3][i] != pair[1][3][i]) <= 2*dg**2+8*sum(res)
            energy += mass*c*dg*(clip(g+dg)-clip(g))
            work -= 2*mass*c*dg*clip(g)
            restricted += mass*c*dg**2*close
    assert restricted <= energy == work <= 8*(gap+4)*width
    assert error == signed <= 2*width
    assert q*distance <= (gap+5)*width


def density(x):
    return F(15, 16)*(1-x*x)**2 if abs(x) <= 1 else F(0)


def cdf(x):
    assert -1 <= x <= 1
    return F(1, 2)+F(15, 16)*(x-F(2, 3)*x**3+x**5/5)


@pytest.mark.parametrize("denominator", [4, 5, 13, 101])
def test_translated_density(denominator):
    rho = F(1, denominator)
    r = 1-2*rho
    assert cdf(F(-1)) == 0 and cdf(F(1)) == 1
    assert F(45, 4)**2/F(15, 16) < 200
    for step in (-rho, rho):
        mass = cdf(r+step)-cdf(-r+step)
        assert 1-72*rho**3 <= mass <= cdf(r)-cdf(-r)
        for j in range(-denominator, denominator+1):
            x = r*j/denominator
            a, b = density(x), density(x+step)
            assert (b-a)**2 <= 200*rho**2*a


@pytest.mark.parametrize("n", [4, 7, 10])
def test_projective_split(n):
    x = (1,)*n
    for k in range(n//2+1):
        y = (-1,)*k+(1,)*(n-k)
        assert diff(x, y) == k
        for s in (-1, 1):
            changed = sum(s*y[i]*y[j] != 1 for i, j in edges(n))
            assert changed == (k*(n-k) if s > 0 else comb(n, 2)-k*(n-k))
            assert 4*changed >= k*n
        for v in signs(n):
            d = diff(x, v)
            if 2*min(d, n-d) < k:
                assert dot(y, v) <= n-k
