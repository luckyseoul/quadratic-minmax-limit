"""Rational checks for the directed shuffle estimate, including all of (14).

All series here have explicit one-sided or two-sided remainder bounds.
The tests do not establish the asymptotic shuffle lemma.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, isqrt

import pytest


K = 1024
S = Q(289, 25)
T = Q(391, 10)
TAU = Q(157, 4)
EPS = Q(1, 10**6)
H = Q(114, 10**5)
GRID = 10**16


def exp_lower(x):
    assert x >= 0
    return sum(x**k/factorial(k) for k in range(61))


def atan_bounds(d):
    lower = sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(32))
    return lower, lower+Q(1, 65*d**65)


def pi_bounds():
    # pi/4 = 4 atan(1/5) - atan(1/239).
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    return 16*a-4*d, 16*b-4*c


def normalizer():
    a, b = pi_bounds()
    lo = isqrt(GRID**2*b.denominator//(2*b.numerator))
    hi = isqrt(GRID**2*a.denominator//(2*a.numerator))+1
    return Q(lo, GRID), Q(hi, GRID)


def enclose_grid(lo, hi):
    assert lo <= hi
    return Q(lo*GRID//1, GRID), Q(-((-hi*GRID)//1), GRID)


@cache
def cdf(z):
    if z < 0:
        a, b = cdf(-z)
        return 1-b, 1-a
    # Taylor bounds for exp(-u), integrated from 0 to z at u=x^2/2.
    term = upper = z
    for k in range(1, 201):
        term *= -z*z/(2*k)
        upper += term/(2*k+1)
    lower = upper-term*z*z/(2*201*403)
    assert 0 <= lower <= upper
    a, b = normalizer()
    return enclose_grid(Q(1, 2)+lower*a, Q(1, 2)+upper*b)


@cache
def bins(shift):
    bounds = [(Q(0), Q(0))]
    for j in range(1, 21):
        z = Q(j, 4)
        a, b = cdf(z-shift)
        c, d = cdf(-z-shift)
        bounds.append((a-d, b-c))
    bounds.append((Q(1), Q(1)))
    result = [(a-d, b-c) for (a, b), (c, d) in zip(bounds[1:], bounds)]
    assert all(0 < a <= b <= 1 for a, b in result)
    assert sum(a for a, _ in result) <= 1 <= sum(b for _, b in result)
    return result


def small_log(x):
    assert 1 <= x <= 2
    t = (x-1)/(x+1)
    n = 14
    partial = 2*sum(t**(2*k+1)/(2*k+1) for k in range(n))
    return partial, partial+2*t**(2*n+1)/((2*n+1)*(1-t*t))


@cache
def neg_log(x):
    assert 0 < x <= 1
    if x == 1:
        return Q(0), Q(0)
    a, b = small_log(Q(2))
    j = 0
    while x < Q(1, 2):
        x *= 2
        j += 1
    lo, hi = small_log(1/x)
    return enclose_grid(j*a+lo, j*b+hi)


@cache
def entropy(p):
    lo = hi = Q(0)
    for (a, b), (c, d) in zip(bins(Q(0)), bins(Q(17, 5))):
        l, u = (1-p)*a+p*c, (1-p)*b+p*d
        lo += l*neg_log(u)[0]
        hi += u*neg_log(l)[1]
    return lo, hi


@cache
def mutual_lower(p):
    if p in (0, 1):
        return Q(0)
    return entropy(p)[0]-(1-p)*entropy(Q(0))[1]-p*entropy(Q(1))[1]


@pytest.mark.parametrize("start", range(0, 100, 5))
def test_support_information(start):
    assert S == Q(17, 5)**2
    for i in range(start, start+5):
        left, right = Q(i, 100), Q(i+1, 100)
        mid = (left+right)/2
        c = max(Q(3, 5), min(Q(1), Q(13, 5)*mid))
        b = (Q(13, 5)-c)/2
        assert c+2*b == Q(13, 5) and 0 < c <= 1 and 0 < b <= 1
        # Lower chord for J plus the two log terms, minus C p(1-p).
        v = mutual_lower(left)
        slope = (mutual_lower(right)-v)/(right-left)
        C = TAU**2/K
        A = slope-neg_log(c)[1]+neg_log(b)[1]-C
        B = v-left*slope-neg_log(b)[1]
        vertex = max(left, min(right, -A/(2*C)))
        for x in (left, right, vertex):
            assert C*x*x+A*x+B >= 0, (i, x)


def multiply(p, q):
    out = [Q(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def test_translated_weighted_gaussian():
    assert 2/exp_lower(32*T/75) < EPS
    assert sum(1/exp_lower(2*T*u*u/3)
               for u in [Q(1, 5), Q(1, 2), Q(1)]) < 1
    y = [Q(3, 2), Q(1)]
    short = [y[0]+T/4, Q(1)]
    long = [y[0]+T, Q(1)]
    den = multiply(short, long)
    num = [x+z+Q(3, 5)*w for x, z, w in
           zip(den, multiply(y, long), multiply(y, short))]
    a = S/(2*T)
    lhs = multiply(y, multiply(den, den))
    rhs = multiply([1+a/2, a], multiply(num, num))
    assert len(lhs) == len(rhs) == 6
    assert all(x-z > 0 for x, z in zip(lhs, rhs))


def test_final_bound():
    assert K == 2**10
    assert 3 < pi_bounds()[0] <= pi_bounds()[1] < Q(22, 7)
    assert 2*S*H**2*exp_lower(S) > pi_bounds()[1]
    assert TAU-T == Q(3, 20)
    rate = EPS+H/2+H**2/(8*(TAU-T))
    assert Q(2*K, 2*K+1)*(Q(1, 2)+rate/(2*TAU))**2 < Q("0.499886")**2


def test_permuted_target_count():
    # Arbitrary positive factors for the three symbols at each output.
    L = 5
    table = [[i+1, 7-i, i*i+1] for i in range(L)]  # 0,+1,-1
    weights = [Q(4, 5), Q(9, 10), Q(9, 10)]
    expanded = 1
    for row in table:
        expanded *= sum(w*a for w, a in zip(weights, row))
    recovered = 0
    for z in range(L+1):
        avg = 0
        for order in permutations(range(L)):
            val = 1
            for i, j in enumerate(order):
                val *= table[j][0] if i < z else sum(table[j][1:])
            avg += val
        part = Q(avg, factorial(L))*comb(L, z)*weights[0]**z*weights[1]**(L-z)
        assert 0 < part <= expanded
        recovered += part
    assert recovered == expanded


def test_paired_edge_identity():
    for n in (2, 3, 4):
        for x in product((-1, 1), repeat=2*n):
            a = [(r+s)//2 for r, s in zip(x[::2], x[1::2])]
            b = [(r-s)//2 for r, s in zip(x[::2], x[1::2])]
            assert sum(u*u+v*v for u, v in zip(a, b)) == n
            for i, j in permutations(range(n), 2):
                block = sum((-1)**t*x[2*i+h]*x[2*j+t]
                            for h, t in product(range(2), repeat=2))
                assert block == 4*a[i]*b[j]
            count = sum(a[i]*a[i]*b[j]*b[j]+a[j]*a[j]*b[i]*b[i]
                        for i, j in combinations(range(n), 2))
            active = sum(map(abs, a))
            assert count == active*(n-active)


def split(inputs, phase):
    # Signed integer numerators of two normalized children.
    size = len(inputs)
    order = [(phase-i) % size for i in range(size)]
    v = [[(-1)**(j+phase)*x for x in inputs[h]] for j, h in enumerate(order)]
    return [[[a+sign*b for a, b in zip(x, y)]
             for x, y in zip(v, v[size//2:])] for sign in [1, -1]]


def test_routing_and_leaf_zeros():
    # K=2, g=5, one receiving split, normalized conference leaf of order 2.
    k, groups, length = 2, 5, 4
    m = groups*length
    eye = [[int(i == j) for j in range(m)] for i in range(m)]
    incoming = [[] for _ in range(groups)]
    for u in range(groups):
        data = eye[length*u:length*(u+1)]
        for i, v in enumerate(split(data, u)):
            incoming[(u+i+1) % groups].extend(v)
    matrix = []
    for u, data in enumerate(incoming):
        for x, y in split(data, 2*u+1):
            matrix.extend([y, x])
    assert len(matrix) == m and all(len(row) == m for row in matrix)
    for i, row in enumerate(matrix):
        for j, other in enumerate(matrix):
            assert sum(a*b for a, b in zip(row, other)) == 4*(i == j)
            eligible = (i//length-j//length) % groups in (1, 2)
            if not eligible:
                assert row[j] == 0
            assert abs(row[j]) <= 1
        assert sum(map(abs, row)) == k*(length-2)
        assert sum(abs(other[i]) for other in matrix) == k*(length-2)
