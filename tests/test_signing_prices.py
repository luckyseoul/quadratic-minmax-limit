"""Small finite checks for the comparison over signings, including adaptive edits."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import atanh, comb, cosh, exp, fsum, log, log1p, sinh, sqrt, tanh

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


@lru_cache(None)
def edges(n):
    return tuple(combinations(range(n), 2))


def project(a, keep):
    return tuple(a[e] for e in keep)


def retained(n, vertices):
    return tuple(e for e, (i, j) in enumerate(edges(n)) if i in vertices and j in vertices)


@lru_cache(None)
def characters(n):
    return tuple(tuple(x[i] * x[j] for i, j in edges(n)) for x in signs(n))


def partition(n, a, beta, modified=(), shift=0.0):
    coeff = tuple(z * (shift if e in modified else beta) for e, z in enumerate(a))
    return fsum(cosh(fsum(w * z for w, z in zip(coeff, row, strict=True)))
                for row in characters(n)) / 2**n


def energy(n, a):
    return max(abs(sum(w*z for w, z in zip(a, row, strict=True))) for row in characters(n))


@lru_cache(None)
def law(n, c, lam):
    d = comb(n, 2)
    values = {}
    for a in signs(d):
        values[a] = (energy(n, a)/n**1.5 if c is None else
                     log(partition(n, a, c/sqrt(n)))/(c*n))
    w = {a: exp(-lam*d*f) for a, f in values.items()}
    z = fsum(w.values())
    return values, {a: val/z for a, val in w.items()}, (log(2) - log(z)/d)/lam


def entropy(p):
    return -fsum(v*log(v) for v in p.values() if v)


def marginal(p, keep):
    out = defaultdict(float)
    for a, w in p.items():
        out[project(a, keep)] += w
    return out


@pytest.mark.parametrize("n,k", [(4, 3), (5, 2), (5, 4)])
@pytest.mark.parametrize("c", [None, 2.1])
def test_restriction_identity(n, k, c):
    d, dk, lam = comb(n, 2), comb(k, 2), 1.4
    f, p, g = law(n, c, lam)
    v, q, b = law(k, c, lam)
    rho = marginal(p, retained(n, range(k)))
    drift = fsum(p[a]*f[a] for a in p)-fsum(rho[x]*v[x] for x in rho)
    diff = entropy(rho)/dk - entropy(p)/d
    div = fsum(rho[x]*log(rho[x]/q[x]) for x in rho)
    assert min(diff, div) > -1e-12
    assert g-b == pytest.approx(drift + (diff+div/dk)/lam, abs=1e-12)
    if k == n-1:
        star = entropy(p)-entropy(rho)
        assert diff == pytest.approx(2/n*(entropy(rho)/dk-star/(n-1)), abs=1e-12)
    tree = marginal(p, range(n-1))
    assert all(abs(z-2**(1-n)) < 1e-13 for z in tree.values())


@pytest.mark.parametrize("kind", ["cut", "two", "star", "all"])
@pytest.mark.parametrize("mask", [3, 13])
def test_completion_noise(kind, mask):
    n, q, c, lam = 4, 0.21, 0.85, 1.3
    d = comb(n, 2)
    beta = c/sqrt(n)
    assert 2*d*sinh(beta)**2/(c*n) < 2*c
    jset = tuple(e for e, (i, j) in enumerate(edges(n)) if
                 {"cut": i < 2 <= j, "two": i < 2, "star": i == 0, "all": True}[kind])
    a = tuple(1-2*((mask >> e) & 1) for e in range(d))
    old = partition(n, a, beta)
    total = mean_log = 0
    for mult in signs(len(jset)):
        b = list(a)
        prob = 1
        for e, z in zip(jset, mult, strict=True):
            b[e] *= z
            prob *= (q if z < 0 else 1-q)
        new = partition(n, b, beta)
        total += prob*new
        mean_log += prob*log(new)
    small = atanh((1-2*q)*tanh(beta))
    modified = partition(n, a, beta, jset, small)
    assert modified <= old + 1e-13
    assert total == pytest.approx(modified*(cosh(beta)/cosh(small))**len(jset))
    assert mean_log-log(old) <= 2*q*len(jset)*sinh(beta)**2
    _, p, _ = law(n, c, lam)
    outside = tuple(e for e in range(d) if e not in jset)
    r = marginal(p, outside)
    eta = log1p(exp(-2*lam*c))
    assert max(p[x]/r[project(x, outside)] for x in p) <= exp(-eta*len(jset))


def outputs(b, kind):
    if kind == "rewrite":
        return [tuple(b[j-1]*(-1)**j for j in range(len(b)))]
    if kind == "erase":
        return [(1,)+b[1:]]
    return [b]+[b[:i]+(-z,)+b[i+1:] for i, z in enumerate(b)]


@pytest.mark.parametrize("kind,multiplicity", [("rewrite", 1), ("erase", 2), ("flip", 4)])
@pytest.mark.parametrize("order", [(0, 1, 2, 3, 4, 5), (2, 4, 5, 0, 1, 3)])
def test_sequential_code_exact(kind, multiplicity, order):
    """Two nonuniform rational laws. Sum over *all* completions for each target."""
    n = 4
    p = {a: F(2**energy(n, a)) for a in signs(6)}
    q = {a: F(4+sum(a)) for a in signs(3)}
    p = {a: v/sum(p.values()) for a, v in p.items()}
    q = {a: v/sum(q.values()) for a, v in q.items()}
    prefix = [defaultdict(F) for _ in range(7)]
    for a, mass in p.items():
        for i in range(7):
            prefix[i][project(a, order[:i])] += mass
    for vertices in combinations(range(n), 3):
        keep = retained(n, vertices)
        sums = defaultdict(F)
        for a, mass in p.items():
            for i, e in enumerate(order):
                if e in keep:
                    mass *= prefix[i][project(a, order[:i])]/prefix[i+1][project(a, order[:i+1])]
            sums[project(a, keep)] += mass
        assert len(sums) == 8 and set(sums.values()) == {F(1)}
        reverse = {x: sum(x in outputs(b, kind) for b in sums) for x in q}
        assert max(reverse.values()) == multiplicity
        assert sum(sums[b]*q[x] for b in sums for x in outputs(b, kind)) == sum(
            reverse[x]*q[x] for x in q) <= multiplicity
        if kind == "erase":
            assert sum(reverse[x]*q[x] for x in q) > 1


@pytest.mark.parametrize("c", [None, 1.8])
def test_price_sign_and_centering(c):
    n, k, lam = 5, 4, 1.6
    d, dk = comb(n, 2), comb(k, 2)
    f, p, g = law(n, c, lam)
    v, q, b = law(k, c, lam)
    # Interleave retained and deleted edges. Check (6) *before* any tail bounds.
    order = (2, 1, 7, 5, 9, 0, 6, 8, 4, 3)
    prefix = [marginal(p, order[:i]) for i in range(d+1)]
    sets = [retained(n, vertices) for vertices in combinations(range(n), k)]
    for a in p:
        prices, lengths = {}, {}
        for i, e in enumerate(order):
            prev = project(a, order[:i])
            u = prefix[i+1][prev+(a[e],)]/prefix[i][prev]
            prices[e] = -u*log(u)-(1-u)*log1p(-u)
            lengths[e] = -log(u)
        assert fsum(lengths.values()) == pytest.approx(-log(p[a]))
        center = fsum(prices.values())/d
        total = 0
        for keep in sets:
            lost = set(order)-set(keep)
            charge = fsum(prices[e]-center for e in lost)
            total += charge
            fluctuations = fsum(lengths[e]-prices[e] for e in lost)
            fluctuations -= len(lost)*(fsum(lengths.values())/d-center)
            target = min(outputs(project(a, keep), "flip"), key=v.get)
            excess = fsum(lengths[e] for e in keep)+log(q[target])
            rhs = g-b+(charge+fluctuations+excess)/(lam*dk)
            assert abs(f[a]-v[target]-rhs) < 1e-12
        assert abs(total) < 1e-12


@pytest.mark.parametrize("logit", [-350, -15, -4, -1, 0])
def test_binary_tail_constant(logit):
    a = logit-log1p(exp(logit))
    b = -log1p(exp(logit))
    h = -exp(a)*a-exp(b)*b
    for j in range(-50, 51):
        t = j/100
        p, q = exp((1-t)*a), exp((1-t)*b)
        assert p*q*(a-b)**2/(p+q)**2 < 16
        assert log(p+q)-t*h <= 8*t*t+1e-13
    for m in (1, 9, 1111):
        for u in (0.05, 1, 7, 9999):
            t = min(0.5, sqrt(u/(8*m)))
            assert 8*m*t*t-t*(8*sqrt(m*u)+4*u) <= -u


def test_template_noise_and_restriction():
    n, q = 4, F(1, 7)
    base = (1, -1, 1, -1, 1, 1)
    for vertices in combinations(range(n), 3):
        keep = retained(n, vertices)
        r = defaultdict(F)
        for eps in signs(len(base)):
            a = tuple(x*z for x, z in zip(base, eps, strict=True))
            flips = eps.count(-1)
            r[project(a, keep)] += q**flips*(1-q)**(len(base)-flips)
        for b in signs(3):
            flips = sum(x != y for x, y in zip(b, project(base, keep), strict=True))
            assert r[b] == q**flips*(1-q)**(3-flips)
    assert 8*64**2 < 65536
    assert (1-2*F(4, 1000)**2/65536)*F(505, 1000)-F(4, 64000) > F(502, 1000)
