"""Small rational identities and numerical saddle checks for pressure edits."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import atanh, comb, cosh, exp, fsum, log, prod, tanh

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


def features(n, mask):
    edges = tuple(combinations(range(n), 2))
    return [tuple(s*x[i]*x[j]*(1-2*((mask >> l) & 1))
                  for l, (i, j) in enumerate(edges)) for s in (-1, 1) for x in signs(n)]


def z_exact(y, scales):
    return sum(prod(t**v for t, v in zip(scales, row, strict=True)) for row in y) / Q(len(y))


def ch(t):
    return (t+1/t)/2


def th(t):
    return (t*t-1)/(t*t+1)


@pytest.mark.parametrize("t", [Q(9, 8), Q(2), Q(13, 4)])
def test_interference(t):
    # t = exp(beta). Keep all 64 assignments in the check.
    z0 = (ch(t**6)+4+3*ch(t**2))/8
    z1 = (ch(t**4)+2*ch(t**2)+1)/4
    v = ch(t**2)
    assert z0-z1 == (v-1)**2*(v+1)/2 > 0
    assert z0 == z_exact(features(4, 0), [t]*6) == z_exact(features(4, 63), [t]*6)
    assert {z_exact(features(4, mask), [t]*6) for mask in range(64)} == {z0, z1}
    assert all(z_exact(features(4, 1 << i), [t]*6) == z1 for i in range(6))


@pytest.mark.parametrize("mask", [0, 1, 5, 25, 44, 63])
def test_product_rounding_exact(mask):
    t = Q(2)
    z = [Q(1, 2), Q(5, 7), Q(1), Q(4, 3), Q(3, 2), Q(2)]
    y = features(4, mask)
    weights = [prod((1+b*th(a)/th(t))/2 for a, b in zip(z, eps, strict=True))
               for eps in signs(6)]
    assert sum(weights) == 1 and min(weights) >= 0
    actual = sum(w*z_exact(y, [t**b for b in eps])
                 for w, eps in zip(weights, signs(6), strict=True))
    assert actual == z_exact(y, z)*prod(ch(t)/ch(a) for a in z)


def dot(a, b):
    return fsum(x*y for x, y in zip(a, b, strict=True))


def law(y, coeff):
    weights = [exp(dot(row, coeff)) for row in y]
    total = fsum(weights)
    return log(total/len(y)), [w/total for w in weights]


def kl(p, q):
    return fsum(x*log(x/y) for x, y in zip(p, q, strict=True))


def saddle(y, beta, anchor):
    """Coordinate optima use the exact change in log odds of one sign."""
    h = [0.]*len(anchor)
    for _ in range(500):
        before = h[:]
        for j in range(len(h)):
            _, prob = law(y, [beta-z for z in h])
            r = dot(prob, [row[j] for row in y])
            h[j] = min(2*beta, max(0., h[j]+atanh(r)-beta+anchor[j]))
        if max((abs(u-v) for u, v in zip(before, h, strict=True)), default=0.) < 1e-13:
            break
    else:
        raise AssertionError("coordinate maximization did not stabilize")
    f, mu = law(y, [beta]*len(h))
    g, prob = law(y, [beta-z for z in h])
    u = [tanh(beta-z) for z in anchor]
    r = [dot(prob, col) for col in zip(*y)]
    excess = [max(0., x-v) for x, v in zip(r, u, strict=True)]
    assert dot(h, [x-v for x, v in zip(r, u, strict=True)]) == pytest.approx(
        2*beta*sum(excess), abs=1e-10)
    lhs = kl(prob, mu)+2*beta*sum(excess)
    assert lhs == pytest.approx(f-g-dot(h, u), abs=1e-10)
    affine_constant = fsum(log(cosh(beta)/cosh(beta-a)) for a in anchor)-dot(anchor, u)
    rounding_cost = fsum(log(cosh(beta)/cosh(beta-x)) for x in h)
    correction = affine_constant + dot(h, u) - rounding_cost
    assert correction + 1e-12 >= (1-tanh(beta)**2)*sum(
        (v-x)**2 for v, x in zip(anchor, h, strict=True))/2
    return h, lhs-affine_constant, correction


@pytest.mark.parametrize("k", range(7))
def test_lifting_restricted_law(k):
    n, beta = 6, 0.33
    # All-positive source. Vary the surviving law, including the orientation.
    y = features(n, 0)
    f, mu = law(y, [beta]*comb(n, 2))
    short = features(k, 0)
    g, base = law(short, [beta]*comb(k, 2))
    _, p = law(short, [(j-2)*0.07 for j in range(comb(k, 2))])
    lifted = [x/2**(n-k) for x in p for _ in range(2**(n-k))]
    assert kl(lifted, mu) == pytest.approx(f-g+kl(p, base), abs=1e-12)


@pytest.mark.parametrize("beta", [0.15, 0.44, 1.03])
def test_strict_single_anchor_and_exact_best(beta):
    y = features(4, 0)
    f, _ = law(y, [beta]*6)
    best = min(law(y, [beta*s for s in eps])[0] for eps in signs(6))
    h, saving, correction = saddle(y, beta, [0.]*6)
    assert 0 < min(h) <= max(h) < beta
    assert max(h)-min(h) < 1e-10
    assert 0 < saving < saving+correction < f-best
    anchor = [2*beta]+[0.]*5
    h, value, extra = saddle(y, beta, anchor)
    assert h == pytest.approx(anchor, abs=1e-12)
    assert value == pytest.approx(f-best, abs=1e-11)
    assert abs(extra) < 1e-11


@pytest.mark.parametrize("n,mask", [(4, 1), (5, 0), (5, 27), (6, 114), (6, 783)])
def test_mixed_anchor(n, mask):
    y = features(n, mask)
    beta, m = 0.28, comb(n, 2)
    h, value, extra = saddle(y, beta, [(j % 7)*beta/3 for j in range(m)])
    f, _ = law(y, [beta]*m)
    g, _ = law(y, [beta-v for v in h])
    assert value+extra == pytest.approx(
        f-g-sum(log(cosh(beta)/cosh(beta-v)) for v in h), abs=1e-10)
