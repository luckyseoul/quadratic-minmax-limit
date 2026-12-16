"""Deterministic checks of the row comparison with a folded reward."""
from itertools import combinations, product
from math import erf, erfc, exp, isclose, pi, sqrt

import pytest


def phi(w, x):
    return exp(-x*x/(2*w))/sqrt(2*pi*w)


def slope(w, x):
    return erf(x/sqrt(2*w))


def mean(w, x):
    if w == 0:
        return abs(x)
    return x*slope(w, x)+2*w*phi(w, x)


def reward(h, b, a):
    return mean(h, max(a, b))+slope(h, b)*min(0, a-b)


def strength(h, b, w):
    if b == 0:
        return (w/h)**0.25
    eta = slope(h, b)
    if w == 0:
        return eta
    lo, hi = eta, 2
    for _ in range(65):
        c = (lo+hi)/2
        if c*slope(w, b*c) > eta:
            hi = c
        else:
            lo = c
    return hi


def fraction(h, b, w):
    if b == 0:
        return 0.5
    u = strength(h, b, w)*b
    return slope(w, u)/(slope(w, u)+2*u*phi(w, u))


@pytest.mark.parametrize("h", [0.007, 0.3, 1, 4])
@pytest.mark.parametrize("scale", [0, 0.015, 0.4, 1, 1.5, 3])
def test_path_endpoints_and_derivative(h, scale):
    b = scale*sqrt(h)
    assert isclose(strength(h, b, h), 1, abs_tol=1e-14)
    assert strength(h, b, 0) == slope(h, b)
    previous = 1
    for theta in [0.005, 0.05, 0.18, 0.6, 0.93, 1.0]:
        w = theta*h
        c = strength(h, b, w)
        t = w*1e-5
        dc = (strength(h, b, w+t)-strength(h, b, w-t))/(2*t)
        rho = fraction(h, b, w)
        assert 0.5 <= rho <= previous + 1e-14
        assert isclose(1-2*w*dc/c, rho, abs_tol=1e-8)
        previous = rho
        for a in [0, 0.2*sqrt(h), b/3, b, b+sqrt(h), 3*sqrt(h)]:
            big = max(a, b)

            def correction(y):
                return mean(h, big)-mean(y, strength(h, b, y)*big)

            assert isclose(correction(0)+strength(h, b, 0)*a, reward(h, b, a),
                           abs_tol=1e-14)
            assert isclose(correction(h), 0, abs_tol=1e-13)
            assert reward(h, b, a) <= mean(h, a)+1e-13
            assert reward(h, b, a)+1e-13 >= slope(h, b)*a+2*h*phi(h, b)
            deriv = (correction(w+t)-correction(w-t))/(2*t)
            u = (1-rho)/(2*w)*mean(w, c*big)+rho*phi(w, c*big)
            assert isclose(deriv, -u, rel_tol=1e-7, abs_tol=1e-7)


@pytest.mark.parametrize("w", [0.003, 0.1, 0.55, 0.98])
@pytest.mark.parametrize("b", [0, 0.25, 0.75, 1.5, 4])
def test_every_candidate_including_positive_deficits(w, b):
    c = strength(1, b, w)
    rho = fraction(1, b, w)
    price = (1-rho)/(2*w)

    def potential(y):
        return price*mean(w, y)+rho*phi(w, y)

    cases = set()
    for i, j in product(range(34), repeat=2):
        a, inverse_d = i/7, (sqrt(w)*j/6 if j < 33 else 6)
        big = max(a, b)
        d = mean(w, inverse_d)
        p = mean(w, c*a)
        # Smallest allowed deficit, so the test includes all larger ones.
        deficit = max(p-d, 0)
        cases.add("tangent" if a <= b else "p>d" if p > d else "p<=d")
        assert potential(inverse_d)+price*deficit >= potential(c*big)-1e-10
    assert cases == {"tangent", "p>d", "p<=d"}


def positive_normal(mu, sigma):
    return mu*erfc(-mu/(sigma*sqrt(2)))/2+sigma*phi(1, mu/sigma)


def two_fields(a, b, delta, overlap):
    # Unit variance Gaussian fields with given overlap. Integrate the first
    # coordinate and take the conditional positive parts exactly.
    sigma = sqrt(1-overlap**2)

    def term(z):
        first = abs(a+z)+delta
        other = b+overlap*z
        if first < 0:
            return phi(1, z)*mean(sigma*sigma, other)
        return phi(1, z)*(first+positive_normal(other-first, sigma)
                          +positive_normal(-other-first, sigma))

    return sum(term(k/1000) for k in range(-10000, 10001))/1000


@pytest.mark.parametrize("m,k", [(2, 1), (6, 1), (6, 4), (12, 11)])
@pytest.mark.parametrize("a,b,delta", [(0, 0, 0), (0.1, -0.7, 0.35),
                                       (0, 1.2, 0.7), (1, -2, -0.2)])
def test_two_spins_with_different_fields_and_scores(m, k, a, b, delta):
    x = [-1]*k+[1]*(m-k)
    overlap = sum(x)/m
    ell = sum(u != v for u, v in combinations(x, 2))
    assert ell == k*(m-k)
    left = two_fields(a, b, delta, overlap)
    for threshold in [0, 0.25, 1, 2, 3.5]:
        # Upper sum for the integrated fraction, including the limit 1
        # at zero for a positive threshold.
        r = (0.5 if threshold == 0 else
             (1+sum(fraction(1, threshold, j/128) for j in range(1, 128)))/128)
        r1 = reward(1, threshold, abs(a))+delta
        r2 = reward(1, threshold, abs(b))
        right = r2+positive_normal(r1-r2, 2*sqrt(ell*r)/m)
        assert left+2e-6 >= right


def test_two_orthogonal_spins_obstruct_full_transfer():
    value = two_fields(0, 0, 0, 0)
    assert isclose(value, 2/sqrt(pi), abs_tol=1e-8)
    r = (2*sqrt(2)-2)**2
    assert isclose(value, mean(1, 0)+positive_normal(0, sqrt(r)), abs_tol=1e-8)
    assert 0.686 < r < 0.687
