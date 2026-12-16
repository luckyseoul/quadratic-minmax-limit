"""Independent finite checks for observing a block of rows."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import erf, exp, isclose, pi, sqrt

import pytest


def density(w, x):
    return exp(-x*x/(2*w))/sqrt(2*pi*w)


def folded(w, x):
    return x*erf(x/sqrt(2*w))+2*w*density(w, x)


@pytest.mark.parametrize("t", [1, 2, 3])
@pytest.mark.parametrize("m", [2, 3, 4])
def test_information_gain_identity(m, t):
    # Deliberately correlated fields on the spins, independent across rows.
    spins = [(1,)+x for x in product([-1, 1], repeat=m-1)]

    def field(i, g, x):
        return abs(sum((i-2*j+g*(j % 2+1))*sign for j, sign in enumerate(x)))

    rows = {(i, g): [field(i, g, x) for x in spins]
            for i in range(t) for g in (-2, 1, 4)}
    means = [[Q(sum(rows[i, g][j] for g in (-2, 1, 4)), 3)
              for j in range(len(spins))] for i in range(t)]
    base = [sum(x[j]*x[k]*(-1)**(j+k) for j, k in combinations(range(m), 2))
            for x in spins]
    realized = centered = info = Q(0)
    for draws in product((-2, 1, 4), repeat=t):
        scores = [p+sum(rows[i, g][j]-means[i][j] for i, g in enumerate(draws))
                  for j, p in enumerate(base)]
        winner = max(range(len(scores)), key=scores.__getitem__)
        realized += max(scores)-max(base)
        centered += max(scores)-base[winner]
        for i, g in enumerate(draws):
            without = [s-a for s, a in zip(scores, rows[i, g])]
            deficit = [max(without)-u for u in without]
            gain = Q(sum(max(a-d for a, d in zip(rows[i, gg], deficit))
                         for gg in (-2, 1, 4)), 3)
            e = gain+deficit[winner]-means[i][winner]
            assert e >= 0
            info += e
    assert info == centered >= realized >= 0


@pytest.mark.parametrize("w", [0.001, 0.1, 0.5, 1, 5])
def test_strict_curvature_and_scale(w):
    for i, j in product(range(26), repeat=2):
        b, a = i*sqrt(w)/3, j*sqrt(w)/5
        d, p = folded(w, b), folded(w, a)
        for loss in [max(0, p-d), max(0, p-d)+0.3]:
            e = d+loss-p
            val = e/(4*w)+(density(w, b)-density(w, a))/2
            assert val+1e-11 >= min(1/(4*w), 0.01/(w*max(1, sqrt(w))))*e**2/(1+e)
        assert isclose(folded(1, b/sqrt(w)), d/sqrt(w))
        assert isclose(density(1, a/sqrt(w)), density(w, a)*sqrt(w),
                       abs_tol=1e-14)
    # Separate cancellation at the lower endpoint.
    a = 0.01
    inc = folded(1, a)-folded(1, 0)
    rem = inc/4+(density(1, a)-density(1, 0))/2
    assert isclose(rem/inc**2, 1/(24*density(1, 0)), rel_tol=0.0001)


@pytest.mark.parametrize("q", [Q(1, 16), Q(1, 4), Q(2, 5)])
@pytest.mark.parametrize("l", [20, 35, 56])
def test_negative_probability_bound(q, l):
    # Exact convolution of a heterogeneous list of centered signs.
    for cut in [0, l//3, l//2, l]:
        law = {Q(0): Q(1)}
        for i in range(l):
            sign = 1 if i < cut else -1
            new = {}
            for s, p in law.items():
                for dx, weight in [(2*q, 1-q), (-2*(1-q), q)]:
                    y = s+sign*dx
                    new[y] = new.get(y, 0)+p*weight
            law = new
        assert sum(law.values()) == 1
        assert sum(x*p for x, p in law.items()) == 0
        v = 4*q*(1-q)*l
        assert sum(x*x*p for x, p in law.items()) == v
        assert sum(x**4*p for x, p in law.items()) <= 4*v**2
        assert sum(p for x, p in law.items() if x < 0 and 64*x*x >= v) >= Q(1, 64)


@pytest.mark.parametrize("m", range(3, 9))
@pytest.mark.parametrize("p", [Q(1, 8), Q(3, 10)])
def test_deterministic_cost_of_independent_flips(m, p):
    edges = {(i, j): 1-2*int((i*i+3*j+i*j) % 7 < 4)
             for i, j in combinations(range(m), 2)}
    k = m//2
    inside = sum(v for (i, j), v in edges.items() if j < k)
    cross = sum(v for (i, j), v in edges.items() if i < k <= j)

    def score(x):
        return sum(v*x[i]*x[j] for (i, j), v in edges.items())

    cap = max(abs(score(x)) for x in product([-1, 1], repeat=m))
    assert max(abs(inside), abs(cross)) <= cap
    drop = 0
    for x in product([-1, 1], repeat=k):
        cnt = x.count(-1)
        mass = p**cnt*(1-p)**(k-cnt)
        drop += mass*(sum(edges.values())-score(x+(1,)*(m-k)))
    assert drop == 2*p*cross+4*p*(1-p)*inside
    assert drop <= 6*p*cap


@pytest.mark.parametrize("b", [Q(1, 5), Q(3, 2), Q(7)])
@pytest.mark.parametrize("ratio", [Q(0), Q(1, 7), Q(1)])
def test_two_bends_and_uniform_rounding(b, ratio):
    # Approximating the mixture of absolute values by rounding the knots.
    knots = [-b-Q(1, 25), -b+Q(1, 15), b-Q(1, 19), b+Q(1, 21)]
    a = ratio*b
    probs = [(1+ratio)/3, (1+ratio)/6, (1-ratio)/4, (1-ratio)/4]
    actual_a = -sum(t*p for t, p in zip(knots, probs))
    cost = sum(abs(abs(t)-b)*p for t, p in zip(knots, probs))
    assert abs(actual_a-a) <= cost
    for g in knots+[-100, 100, -b, b, 0, b/3]:
        f = sum(abs(g-t)*p for t, p in zip(knots, probs))
        target = ((b+a)*abs(g+b)+(b-a)*abs(g-b))/(2*b)
        assert abs(f-target) <= cost
        if abs(g) <= b:
            assert target == b+ratio*g
        if ratio == 1:
            assert target == abs(g+b)


@pytest.mark.parametrize("h", [0.1, 0.5, 1, 5])
@pytest.mark.parametrize("b", [0, 0.4, 2, 5])
def test_table_excess(h, b):
    eta = erf(b/sqrt(2*h))
    for a in [0, b/3, b/2, b, b+1, b+5, 50]:
        reward = folded(h, max(a, b))+eta*min(a-b, 0)
        assert -1e-12 <= reward-a <= 2*h*density(h, b)+1e-12
        assert -1e-12 <= folded(h, a)-reward <= max(b-a, 0)**2/sqrt(2*pi*h)+1e-12
