"""Finite arithmetic checks for the affine allocation proof."""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, isqrt

import pytest


def q_cycle(v):
    return sum(v[i]*(v[(i+1) % 5]-v[(i+2) % 5]) for i in range(5))


def test_cycle_prices():
    for v in product(range(-2, 3), repeat=5):
        b1 = sum(abs(x) == 1 for x in v)
        b2 = sum(abs(x) == 2 for x in v)
        assert 5*abs(q_cycle(v)) <= 7*(b1+3*b2)
        if b2 == 0:
            assert abs(q_cycle(v)) <= b1
        if b1 == 5:
            assert abs(q_cycle(v)) <= 4
    assert q_cycle((1, 1, 0, -1, 0)) == 3
    assert q_cycle((1, 2, 0, -2, -2)) == 14
    assert q_cycle((1, 1, -1, -1, -1)) == 4
    assert 5*F(3, 10)*F(14, 4) == F(21, 4)
    assert F(4, 5) < (31*F(9966, 10000)-30)**2


@pytest.mark.parametrize("k", range(1, 5))
def test_odd_rule_moments(k):
    half = list(product((-1, 1), repeat=k-1))
    m = len(half)
    for rule in product((-1, 1), repeat=m):
        b = [sum(f*x[i] for x, f in zip(((1,)+r for r in half), rule))
             for i in range(k)]
        if k < 3:
            assert sum(map(abs, b)) == m and max(map(abs, b)) == m
        elif k == 3:
            assert sorted(map(abs, b)) in ([0, 0, 0], [0, 0, 4], [2, 2, 2])
        l = sum(x*x for x in b)
        assert l <= m*m
        assert m*m+l-2*m*max(map(abs, b)) <= 15*(m*m-l)
        r = [sum(x*y for x, y in zip((1,)+v, b)) for v in half]
        var = 2*(l*l-sum(x**4 for x in b))
        assert sum((x*x-l)**2 for x in r) == m*var
        assert sum(x*x*(x*x-l)**2 for x in r) <= 5*m*l*var


def row(q, a, u):
    return 1 if pow((u-a) % q, (q-1)//2, q) != q-1 else -1


@pytest.mark.parametrize("q", [5, 7, 11, 13])
def test_cross_energy_at_all_site_pairs(q):
    n, mult = 4, 2
    c = [pow(mult, i, q) for i in range(n)]
    if len(set(c)) < n:
        c = list(range(n))

    def x(i, t, u):
        return -1 if (i*t+t*u+i+3*u*u) % 7 < 4 else 1

    w = [[[row(q, (a+i+t) % q, u) for u in range(q)] for a in range(q)]
         for i in range(n) for t in range(q)]

    def entry(i, t, a, u):
        return w[i*q+t][a][u]

    pairs = set()
    physical = expanded = 0
    for a, b in product(range(q), repeat=2):
        t = [(b+c[i]*a) % q for i in range(n)]
        z = [sum(entry(i, t[i], a, u)*x(i, t[i], u) for u in range(q))
             for i in range(n)]
        for i, j in combinations(range(n), 2):
            key = (i, j, t[i], t[j])
            assert key not in pairs
            pairs.add(key)
            sign = (-1)**(i*j+a+b)
            expanded += sign*z[i]*z[j]
            # Recover the slope from the physical labels independently.
            slope = (t[i]-t[j])*pow(c[i]-c[j], -1, q) % q
            for u, v in product(range(q), repeat=2):
                physical += (sign*x(i, t[i], u)*x(j, t[j], v)
                             * entry(i, t[i], slope, u)*entry(j, t[j], slope, v))
    assert len(pairs) == n*(n-1)*q*q//2
    assert expanded == physical


def test_conditional_signs_and_unused_lines():
    def maj(x, y, z):
        return 1 if x+y+z > 0 else -1

    for a, b, c, d, e, f in product((-1, 1), repeat=6):
        for matched in (False, True):
            acc = 0
            for shared, u, v, w, r, other in product((-1, 1), repeat=6):
                first = maj(a*shared, b*u, c*v)
                second = maj(d*(shared if matched else other), e*w, f*r)
                acc += first*second
            assert acc == (16*a*d if matched else 0)


def test_simultaneous_digit_bins():
    # Exact integer endpoint checks, including several demands in a cylinder.
    n, D, K = 4, 5, 64
    q = 17*K**n+11  # No primality needed for this placement lemma.
    lo = (3*q+K-1)//K
    hi = (q*(K-3*D)-1)//(K*D)
    for bins in product(range(D), repeat=n):
        prefix = sum((K*j//D)*K**(n-1-i) for i, j in enumerate(bins))
        start = (prefix*q+K**n-1)//K**n
        for a in (start, start+16):
            assert a*K**n//q == prefix
            for i, j in enumerate(bins):
                t = (a*K**i) % q
                assert j*q <= D*(t+lo) <= D*(t+hi) < (j+1)*q


@pytest.mark.parametrize("q", [7, 11, 13])
def test_column_pair_average(q):
    for count in range(1, q+1):
        squared = sum(sum(row(q, a, u)*row(q, a, v) for a in range(count))**2
                      for u, v in product(range(q), repeat=2))
        # Frobenius square is bounded by rank times fourth operator power.
        assert squared <= count*(q+2*(isqrt(q)+1)+1)**2


@pytest.mark.parametrize("q", [7, 13, 17])
def test_even_moment_comparison(q):
    # Clear both probability denominators before comparing squares.
    weights = (2, -5, 0, -1, 3)
    k = len(weights)
    fair = [sum(x*y for x, y in zip(weights, signs))
            for signs in product((-1, 1), repeat=k)]
    for h in range(1, 5):
        total = sum(y**(2*h) for y in fair)
        norm2 = sum(x*x for x in weights)
        assert total*2**h*factorial(h) <= len(fair)*factorial(2*h)*norm2**h
        for rows in combinations(range(q), k):
            actual = sum(sum(x*row(q, a, u) for x, a in zip(weights, rows))**(2*h)
                         for u in range(q))
            diff = actual*len(fair)-total*q
            assert diff**2 <= q*(4*h*len(fair)*sum(map(abs, weights))**(2*h))**2
