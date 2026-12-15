"""Check conditional two-point identities and the square of the optimized row field."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, exp, fsum, log, tanh

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


def dot(a, b):
    return sum(i*j for i, j in zip(a, b, strict=True))


def quadratic(b, x):
    return sum(z*x[i]*x[j] for z, (i, j) in zip(b, combinations(range(len(x)), 2), strict=True))


@pytest.mark.parametrize("u", [F(1, 16), F(1, 2), F(99, 100)])
@pytest.mark.parametrize("p", [F(1, 21), F(1, 2), F(4, 5)])
def test_edge_covariance(u, p):
    for i in range(-19, 20):
        z = F(i, 20)
        plus = (z+u)/(1+u*z)
        minus = (z-u)/(1-u*z)
        mean = 2*p-1
        cov = p*(1-mean)*plus-(1-p)*(1+mean)*minus
        assert cov == 2*p*(1-p)*(plus-minus)
        assert all(cov >= 4*p*(1-p)*u*(1-y*y)/(1+u)**2 for y in (plus, minus))


@pytest.mark.parametrize("n", [4, 5, 6])
@pytest.mark.parametrize("temp", [0.6, 1.3, 4.1])
def test_replica_entropy(n, temp):
    b = tuple(1-2*((413935 >> i) & 1) for i in range(comb(n, 2)))
    states = [(s, x, tuple(s*x[i]*x[j] for i, j in combinations(range(n), 2)))
              for x in signs(n) for s in (-1, 1)]
    energy = [dot(b, y) for _, _, y in states]
    best = max(energy)

    def pressure(t):
        return best+t*log(fsum(exp((v-best)/t) for v in energy))

    raw = [exp((v-best)/temp) for v in energy]
    prob = [v/fsum(raw) for v in raw]
    entropy = -fsum(p*log(p) for p in prob)
    step = 1e-5
    assert (pressure(temp+step)-pressure(temp-step))/(2*step) == pytest.approx(entropy, abs=1e-8)
    sums = fsum(exp((abs(quadratic(b, x))-best)/temp) for x in signs(n))
    assert log(sums) <= (pressure(temp)-best)/temp+1e-12 <= entropy+1e-10
    expected = dist = 0
    for j, (_, x, y) in enumerate(states):
        for k, (_, v, w) in enumerate(states):
            count = (len(y)-dot(y, w))//2
            diff = (n-abs(dot(x, v)))//2
            assert n*diff <= 4*count
            expected += prob[j]*prob[k]*count
            dist += prob[j]*prob[k]*diff
    means = [fsum(p*y[i] for p, (_, _, y) in zip(prob, states, strict=True))
             for i in range(len(b))]
    assert expected == pytest.approx(fsum(1-z*z for z in means)/2, abs=1e-11)
    a = dist/n
    assert entropy <= log(4)-n*(a*log(a)+(1-a)*log(1-a))+1e-12
    assert 1/tanh(1/temp) <= 1+temp


@pytest.mark.parametrize("n", [4, 5, 6])
@pytest.mark.parametrize("h", [F(1, 4), F(3, 4), F(999, 1000)])
@pytest.mark.parametrize("orientation", [-1, 1])
def test_field_cancellation(n, h, orientation):
    b = tuple(1-2*((12121 >> i) & 1) for i in range(comb(n, 2)))
    energy = {x: orientation*quadratic(b, x) for x in signs(n)}
    winner, response, groups = {}, {}, {}
    for a in signs(n):
        scores = {x: value+h*dot(a, x) for x, value in energy.items()}
        top, z = max((value, x) for x, value in scores.items())
        winner[a] = z
        family = [x for x, v in scores.items() if v >= top-4*h]
        keys = [tuple(x[i]*z[i] for x in family) for i in range(n)]
        key = max(set(keys), key=keys.count)
        groups[a] = {i for i, k in enumerate(keys) if k == key}
        response[a] = dot(a, z)
        assert 0 <= top-max(energy.values()) <= h*response[a]
        flexible = sum(keys[i] != keys[j] and orientation*z[i]*z[j]*v == 1
                       for v, (i, j) in zip(b, combinations(range(n), 2), strict=True))
        assert (n-len(groups[a]))*n <= 4*flexible+h*n
    rhs = 0
    for a in signs(n):
        bound = 0
        count = n-len(groups[a])
        for i in range(n):
            other = a[:i]+(-a[i],)+a[i+1:]
            delta = winner[a][i]*response[a]-winner[other][i]*response[other]
            if i in groups[a]:
                assert all(winner[a][i]*winner[a][j] == winner[other][i]*winner[other][j]
                           for j in groups[a])
                assert abs(delta) <= 2*(1+count)
            bound += abs(delta)
            rhs += a[i]*delta
        assert bound <= 2*n*(1+2*count)
    assert rhs == 2*sum(z*z for z in response.values())
