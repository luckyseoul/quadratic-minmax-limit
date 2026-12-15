"""Check the finite algebra of the entropy penalty and common temperature."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, exp, fsum, log, prod, sqrt

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


def signing(n, mask):
    return tuple(1-2*((mask >> j) & 1) for j in range(comb(n, 2)))


def form(a, x):
    return sum(v*x[i]*x[j]
               for v, (i, j) in zip(a, combinations(range(len(x)), 2), strict=True))


def histogram(n, mask):
    a = signing(n, mask)
    return Counter(s*form(a, x) for x in signs(n) for s in (-1, 1))


def law(hist, t):
    """Return log probabilities on energy classes and their average score."""
    ceiling = max(hist)
    scores = {y: log(count) + (y-ceiling)/t for y, count in hist.items()}
    log_mass = log(fsum(exp(z) for z in scores.values()))
    log_prob = {y: z-log_mass for y, z in scores.items()}
    energy = fsum(y*exp(lp) for y, lp in log_prob.items())
    pressure = ceiling/t + log_mass - log(sum(hist.values()))
    return log_prob, energy, pressure


def relative(log_prob, reference):
    return fsum(exp(v)*(v-reference[y]) for y, v in log_prob.items())


def reference(hist):
    return {y: log(count/sum(hist.values())) for y, count in hist.items()}


def selected(hist, k):
    if len(hist) == 1:
        return 0, reference(hist), 0, 0, 0
    left, right = 0, sqrt(log(sum(hist.values())))/k
    for _ in range(72):
        mid = (left+right)/2
        lp, e, f = law(hist, mid)
        if relative(lp, reference(hist)) > k*k*mid*mid:
            left = mid
        else:
            right = mid
    d = relative(lp, reference(hist))
    return mid, lp, e, d, mid*f + k*k*mid**3/3


@pytest.mark.parametrize("n,mask", [(2, 1), (3, 5), (5, 352), (6, 142),
                                    (7, 35218), (8, 352987)])
@pytest.mark.parametrize("k", [1.5, 100])
def test_temperature_and_competitors(n, mask, k):
    hist = histogram(n, mask)
    t, lp, e, d, value = selected(hist, k)
    assert d == pytest.approx(k*k*t*t, abs=1e-11)
    assert 0 < d <= n*log(2) + 1e-12
    assert value == pytest.approx(e-2*d**1.5/(3*k), abs=1e-11)
    assert max(hist)-2*(n*log(2))**1.5/(3*k)-1e-11 <= value <= max(hist)
    assert 1.5*value/(n*t) == pytest.approx(1.5*e/(n*t)-d/n, abs=1e-10)
    _, _, f = law(hist, t)
    for m in (0, 1, n-1, n, n+1):
        other = histogram(m, mask)
        tb, pb, eb, db, vb = selected(other, k)
        at_t, e_at_t, other_f = law(other, t)
        remainder = relative(pb, at_t) + k*k/3*(t-tb)**2*(1+2*tb/t)
        assert remainder >= -1e-10
        assert other_f-f == pytest.approx((vb-value)/t + remainder, abs=1e-9)
        # The variational lower bound using a law away from its best temperature.
        d_at_t = relative(at_t, reference(other))
        assert vb >= e_at_t-2*max(0, d_at_t)**1.5/(3*k)-1e-10


@pytest.mark.parametrize("n", [2, 3, 4, 5])
def test_prediction_residual_and_activation(n):
    a = signing(n, 713)
    # A nonuniform joint law of the orientation and spins, with rational weights.
    states = list(signs(n+1))
    weights = [1+(i*i+5*i+91) % 17 for i in range(len(states))]
    mass = sum(weights)
    law_q = {v: F(w, mass) for v, w in zip(states, weights, strict=True)}
    phi = max(abs(form(a, x)) for x in signs(n))
    residual = cross = predicted_square = noise_square = F(0)
    for state, prob in law_q.items():
        s, x = state[0], state[1:]
        means = []
        for i in range(n):
            group = [(z, p) for z, p in law_q.items() if z[:i+1] == state[:i+1]]
            means.append(sum(p*z[i+1] for z, p in group)/sum(p for _, p in group))
        eps = [v-m for v, m in zip(x, means, strict=True)]
        cumulative = [F(0)]*n
        for edge, (j, i) in zip(a, combinations(range(n), 2), strict=True):
            cumulative[i] += edge*eps[j]
        predicted_square += prob*sum(m*m for m in means)
        noise_square += prob*sum(v*v for v in cumulative)
        cross += prob*s*sum(m*v for m, v in zip(means, cumulative, strict=True))
        residual += prob*s*(form(a, x)-form(a, means))
        available = F(0)
        for bits in product((0, 1), repeat=n):
            weight = prod((1-abs(m)) if bit else abs(m)
                          for m, bit in zip(means, bits, strict=True))
            if not weight:
                continue
            maximum = max(s*form(a, [bit*v for bit, v in zip(bits, y, strict=True)])
                          for y in signs(n))
            available += weight*maximum
        assert phi-s*form(a, means) >= available
    assert cross == residual
    assert residual**2 <= predicted_square*noise_square
    assert noise_square <= comb(n, 2)


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6])
def test_random_response(n):
    a = signing(n, 6729)
    phi = max(abs(form(a, x)) for x in signs(n))
    walk = F(sum(abs(sum(y)) for y in signs(n-1)), 2**(n-1))
    assert walk**2 >= F(n-1, 2)
    for s in (-1, 1):
        expected = F(0)
        for x in signs(n):
            fields = [0]*n
            for entry, (i, j) in zip(a, combinations(range(n), 2), strict=True):
                fields[i] += entry*x[j]
                fields[j] += entry*x[i]
            rounded_mean = [F(2*v + s*(1 if h >= 0 else -1), 3)
                            for v, h in zip(x, fields, strict=True)]
            expected += s*form(a, rounded_mean)/2**n
        assert max(s*form(a, x) for x in signs(n)) >= expected
        assert 9*expected >= 2*n*walk-phi


def test_entropy_numerics():
    assert F(2, 400) < F(8, 100)**2
    assert F(92, 100)**3 > F(88, 100)**2
    assert F(2, 81) > F(15, 100)**2
    assert F(15, 100)*(F(88, 100)-F(1, 100))-F(1, 15)-F(1, 20) > F(1, 100)
