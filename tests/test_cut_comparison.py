"""Finite checks of the cut comparison draft. No assertion about convergence."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, exp, log, sqrt

import pytest


def spins(n):
    return list(product((-1, 1), repeat=n))


def pairs(n):
    return list(combinations(range(n), 2))


@pytest.mark.parametrize("n", range(2, 8))
@pytest.mark.parametrize("amplitude", [1, 3])
def test_add_one_event_is_integral_of_cuts(n, amplitude):
    edges = pairs(n)
    states = spins(n)
    scores = [sum(((13*i + 17*j + n) % 5 - 2) * x[i]*x[j]
                  for i, j in edges) + x[0] for x in states]
    top = max(scores)
    win = states[scores.index(top)]
    signed_rates = {e: (151*i + 43*n) % 13 - 6 for i, e in enumerate(edges)}
    increase = sum(signed_rates[i, j]*Q(
        sum(max(y + a*x[i]*x[j] for x, y in zip(states, scores)) - top
            for a in (-amplitude, amplitude)), 2) for i, j in edges)
    # Scores and jump sizes are integral. Use half-open unit intervals.
    integral = 0
    for r in range(2*amplitude):
        words = [tuple(win[i]*x[i] for x, y in zip(states, scores)
                       if y >= top - r) for i in range(n)]
        for c in set(words):
            integral += sum(w for (i, j), w in signed_rates.items()
                            if (words[i] == c) != (words[j] == c))
    assert Q(integral, 4) == increase


@pytest.mark.parametrize("m", range(2, 11))
@pytest.mark.parametrize("t", (1, 2, 4))
def test_uniform_degrees_and_opposite_orientation(m, t):
    h = Q(t, m-1)
    d = comb(m, 2)*h
    assert d == Q(m*t, 2)
    for k in range(t+1):
        for ell in range(m+1):
            cross = k*(m-ell)+(t-k)*ell
            inner = ell*(m-ell)
            assert cross >= h*inner
            assert m*t-cross + d >= h*(comb(m, 2)-inner)
            if (k, ell) == (0, 1):
                assert cross == h*inner
            if (k, ell) == (t, 0):
                # The scalar price cannot be reduced for arbitrary responses.
                assert m*t-cross == 0 < h*(comb(m, 2)-inner) == d


def test_uncorrected_transfer_fails_for_two_signed_responses():
    # s flips, x flips only on the restored vertex 0.
    players = [(1, (1, 1, 1)), (-1, (-1, 1, 1))]

    def gain(edges):
        return Q(sum(max(s*sum(a*x[i]*x[j] for a, (i, j) in zip(z, edges))
                         for s, x in players)
                     for z in spins(len(edges))), 2**len(edges))

    assert gain([(0, 1), (0, 2)]) == 0
    assert gain([(1, 2)]) == 1


@pytest.mark.parametrize("b", [Q(1), Q(8, 7), Q(11, 9), Q(3)])
def test_fixed_mean_derivative_kernel(b):
    # Check the integration identity against monomials F(w)=w^p.
    v = b*b-1
    p_plus, p_minus = (b+1)/(2*b), (b-1)/(2*b)
    assert p_plus*b - p_minus*b == 1
    assert p_plus*(b-1)**2 + p_minus*(-b-1)**2 == v

    def integrate(k):
        return (b**(k+1)-(-b)**(k+1))/(k+1)

    assert b-1 >= 0
    assert (b*integrate(0) + integrate(1)/b)/(4*b*b) == Q(1, 2)
    for p in range(2, 13):
        expected = p*(p-1)*(b*integrate(p-2)+integrate(p-1)/b)/(4*b*b)
        # Even moments are b^p and odd moments b^(p-1).
        j = p - p % 2
        assert expected == j*b**(j-2)/2
        cov = (p_plus*(b-1)*p*b**(p-1) + p_minus*(-b-1)*p*(-b)**(p-1))
        assert cov == v*p*(b**(p-1)-(-b)**(p-1))/(2*b)


@pytest.mark.parametrize("v", [0.0, 0.015, 0.32, 2.0])
def test_log_sum_derivative(v):
    b = sqrt(1+v)
    for bias, temp in product((-12, -0.8, 0, 3, 11), (1.5, 8, 21)):
        def data(w):
            x = exp((bias+w)/temp)
            return temp*log(x+1/x), (x-1/x)/(x+1/x)

        fp, mp = data(b)
        fm, mm = data(-b)
        disagreement = ((b+1)*(1-mp**2) + (b-1)*(1-mm**2))/(4*b)
        derivative = ((b+1)*mp - (b-1)*mm - (fp-fm)/b)/(4*b*b)
        ratio = derivative*temp/disagreement
        assert exp(-4*b/temp) <= ratio <= exp(4*b/temp)


@pytest.mark.parametrize("v", [Q(15, 49), Q(1, 1000), Q(13)])
def test_automatic_survivor_credit(v):
    for m, theta in product((2, 9, 231, 10**6), (Q(0), Q(2, 3), Q(1))):
        u = v*(1+theta/(m-1))
        scale2 = (1+u)/(1+v)
        assert scale2 == 1+theta*v/((1+v)*(m-1))
        excess = v*comb(m+1, 2)-theta*v*m/2-scale2*v*comb(m, 2)
        assert excess == v*m*(1-theta/2-theta*v/(2*(1+v))) >= 0


@pytest.mark.parametrize("m,t", [(2, 1), (3, 2), (5, 2), (6, 3)])
def test_fields_can_reselect_the_survivor(m, t):
    for signs in spins(t):
        def field(x, i):
            return sum((1-2*((k*k+i*k+i) % 5 < 2))*signs[i]*a
                       for k, a in enumerate(x))

        for x in spins(m):
            base = sum((1-2*((i*j) % 3 == 1))*x[i]*x[j] for i, j in pairs(m))
            for z in (-11, 0, 4):
                expected = abs(z+base) + sum(abs(field(x, i)) for i in range(t))
                assert expected == max(abs(z+base+sum(u*field(x, i)
                                                       for i, u in enumerate(y)))
                                       for y in spins(t))


@pytest.mark.parametrize("m", range(2, 10))
def test_balanced_shift_minimizes_absolute_field(m):
    q = Q(1, 16)
    b = 1/(1-2*q)
    p = (b*b-1)/(2*b*b)
    # Convolution gives the row law separately for each number of plus signs.
    scores = []
    for r in range(m+1):
        scores.append(sum(abs(b*(2*r-m-2*i+2*j)) *
                          comb(r, i)*comb(m-r, j)*q**(i+j)*(1-q)**(m-i-j)
                          for i in range(r+1) for j in range(m-r+1)))
    assert scores[m//2] == min(scores)
    h = m//2
    walk = sum(2*b*comb(h, k)*p**k*(1-p)**(h-k)
               *sum(Q(comb(k, j)*abs(k-2*j), 2**k) for j in range(k+1))
               for k in range(h+1))
    assert walk <= min(scores)
    if m % 2 == 0:
        assert walk == min(scores)


def test_scalar_cost_is_gap_sensitive():
    for plus, minus, z in product(range(-4, 5), range(-4, 5), range(8)):
        shifted = sum(max(plus+w, minus-w) for w in (-z, z))
        assert shifted-2*max(plus, minus) == max(0, 2*z-abs(plus-minus))
