"""Exact checks for the prediction argument and its numerical margins."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial

import pytest


def test_k_series_and_strict_margins():
    scale = 10**16
    term = total = scale
    for j in range(1, 2001):
        term = term * (4*j-3) // (4*j)
        total += term // (2*j+1)
    k = F(381, 1000)
    assert F(7*total, 22*scale) > k

    entropy = F(52, 1000)
    q = F(1024, 10000)
    assert q/2 + q**2/12 > entropy
    assert q/2 < F(2263, 10000)**2
    r = 1-F(11, 7)*entropy
    a, b, c, d = F(8206, 10000), F(4, 7), F(5527, 10000), F(5, 6)
    assert a*a + b*b < 1 and c*c + d*d < 1
    assert a-b/d*(1-c) > 0
    lower = 2*k*b*r*(a*r + b/d*(1-(1-c)*r)) - (b/d)**2/2
    assert lower > F(2277, 10000)

    lam = F(12, 5)
    exp_lower = sum((2*lam)**j/factorial(j) for j in range(24))
    assert (entropy-1/exp_lower)/lam > F(182, 10000)
    integrated = F(4, 5)*F(22, 7)**2 / (26*12)
    assert (entropy-integrated)/13 > F(205, 100000)


# Use unequal conditional probabilities, with one coordinate determined by
# the others. No sign symmetry or uniformity inside a score level is needed.
N = 5
VERTICES = tuple(range(N))
EDGES = tuple((i, j) for i in VERTICES for j in range(i+1, N))
A = [[0 if i == j else (-1)**((i+1)*(j+1) + i+j + (abs(i-j) == 1))
      for j in VERTICES] for i in VERTICES]
SPINS = [x for x in product((-1, 1), repeat=N)
         if x[0]*x[1]*x[3] == x[4]]
WEIGHTS = [1 + (i*7 % 13) for i in range(len(SPINS))]
MASS = sum(WEIGHTS)


def energy(x):
    return sum(A[i][j]*x[i]*x[j] for i, j in EDGES)


@pytest.mark.parametrize("first", VERTICES)
def test_prediction_every_order(first):
    for tail in permutations([i for i in VERTICES if i != first]):
        order = (first,) + tail
        means = [[F(0)] * N for _ in SPINS]
        for j, v in enumerate(order):
            keys = [tuple(x[i] for i in order[:j]) for x in SPINS]
            mass, numerator = defaultdict(int), defaultdict(int)
            for x, w, key in zip(SPINS, WEIGHTS, keys):
                mass[key] += w
                numerator[key] += w*x[v]
            for m, key in zip(means, keys):
                m[v] = F(numerator[key], mass[key])
        covariance = [[F(0)]*N for _ in VERTICES]
        gain = prediction = l2 = variance = second = F(0)
        for x, w, m in zip(SPINS, WEIGHTS, means):
            p = F(w, MASS)
            e = [x[i]-m[i] for i in VERTICES]
            gain += p*(energy(x)-energy(m))
            for i, j in EDGES:
                covariance[i][j] += p*e[i]*e[j]
            for j, v in enumerate(order):
                h = sum(A[u][v]*e[u] for u in order[:j])
                prediction += p*m[v]*h
                l2 += p*m[v]**2
                variance += p*(N-1-j)*(1-m[v]**2)
                second += p*h**2
        assert all(covariance[i][j] == 0 for i, j in EDGES)
        assert gain == prediction
        assert second == variance
        assert gain**2 <= l2 * variance <= l2 * F(N*N, 2)


def test_asymmetric_path_terms_and_chord():
    # Exercise the cancellation with two endpoint means, unequal weights
    # and vertices in both orders of each pair.
    r = [F(1), F(0), F(3, 4), F(0), F(4, 7)]
    b, d, v = F(4, 7), F(5, 6), F(2, 9)
    c = F(5527, 10000)
    path = [[sum(A[i][k]*A[k][j] for k in VERTICES)
             for j in VERTICES] for i in VERTICES]
    assert any(path[i][j]*r[i]*r[j] for i, j in EDGES)
    for t in r:
        assert (1-(1-c)*t)**2 <= 1-d*d*t*t
    for i, j in EDGES:
        factor = A[i][j]*path[i][j]
        plus = factor*(b*v*r[i])*(b*v*r[j])
        minus = -factor*(d*v*r[i])*(d*v*r[j])
        assert plus + (b/d)**2*minus == 0
