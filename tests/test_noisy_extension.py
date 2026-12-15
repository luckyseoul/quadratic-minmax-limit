"""Exact checks of compression, mean extension, shell size and packing inequalities."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, exp, factorial, log, prod, sqrt

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


def avg(it):
    values = list(it)
    return sum(values, F(0))/len(values)


def lazy(m, p):
    mass = {0: F(1)}
    for _ in range(m):
        out = defaultdict(F)
        for z, v in mass.items():
            out[z] += v*(1-p)
            out[z-1] += v*p/2
            out[z+1] += v*p/2
        mass = out
    return mass


def lazy_width(m, p):
    return sum(abs(z)*v for z, v in lazy(m, p).items())


@pytest.mark.parametrize("m", [2, 3, 4, 5, 9, 13, 23, 44])
def test_lazy_walk(m):
    p = F(2, m)
    w = lazy_width(m, p)
    assert w >= 1
    if m in (2, 3):
        assert w == {2: 1, 3: F(10, 9)}[m]
    else:
        partial = sum(F(2**k, factorial(k))*lazy_width(k, F(1)) for k in range(1, 6))
        assert partial == F(15, 2)
        upper = sum(F(2**k, factorial(k)) for k in range(9))+F(2**9, factorial(9))*F(5, 4)
        assert upper < partial
    assert lazy_width(m+1, p) >= w
    assert lazy_width(m, (1+p)/2) >= w


def w_law(z, width):
    sign = (z > 0)-(z < 0)
    return [(w, (1+w*sign/width)/2) for w in (-1, 1)]


@pytest.mark.parametrize("m,p", [(3, F(2, 3)), (4, F(1, 2)), (5, F(3, 7))])
def test_fair_given_masks_and_full_linear_mean(m, p):
    mean = lazy_width(m, p)
    first = defaultdict(F)
    for mask in product((0, 1), repeat=m):
        k = sum(mask)
        weight = p**k*(1-p)**(m-k)
        total = defaultdict(F)
        for coins in signs(k):
            z = sum(coins)
            for w, prob in w_law(z, mean):
                total[w] += prob/2**k
                first[w] += weight*prob*z/2**k
        assert total == {-1: F(1, 2), 1: F(1, 2)}
    assert first == {-1: F(-1, 2), 1: F(1, 2)}


def conditional_edge(gauge, template, p):
    """Return each compressed output's joint mass and unnormalized edge moment."""
    width = lazy_width(len(gauge), p)
    mass, moment = defaultdict(F), defaultdict(F)
    for fresh in product((-1, 0, 1), repeat=len(gauge)):
        raw = [z if z else a for z, a in zip(fresh, template, strict=True)]
        prob = prod(p/2 if z else 1-p for z in fresh)
        z = sum(v*x for v, x in zip(fresh, gauge, strict=True))
        value = sum(v*x for v, x in zip(raw, gauge, strict=True))
        for w, chance in w_law(z, width):
            mass[w] += prob*chance
            moment[w] += prob*chance*value
    return mass, moment


@pytest.mark.parametrize("mask", [0, 149])
def test_two_groups_share_auxiliary_signs(mask):
    # Two groups of three old vertices and one retained vertex.
    # Factor disjoint-edge sums, keeping all shared auxiliary signs until the end.
    p = F(2, 3)
    target = tuple(1-2*((mask >> i) & 1) for i in range(9))
    mass = defaultdict(F)
    moments = defaultdict(lambda: [F(0)]*4)
    # The 9-fold sum uses the exact conditional mean one mask position at a time.
    # With output w fixed, each masked residual mean is unchanged by fairness.
    for sigma in signs(6):
        groups = (sigma[:3], sigma[3:], tuple(x*y for x, y in product(sigma[:3], sigma[3:])))
        laws = [conditional_edge(g, target[:3], p) for g in groups[:2]]
        unused = (1-p)*sum(x*y for x, y in zip(target, groups[2], strict=True))
        assert lazy_width(9, p) > 1
        laws.append(({-1: F(1, 2), 1: F(1, 2)}, {w: (w+unused)/2 for w in (-1, 1)}))
        internal = sum(x*y for block in groups[:2] for x, y in combinations(block, 2))
        for out in signs(3):
            weight = prod(laws[i][0][w] for i, w in enumerate(out))/64
            assert weight == F(1, 512)
            mass[out] += weight
            for i, w in enumerate(out):
                moments[out][i] += weight*laws[i][1][w]/laws[i][0][w]
            moments[out][3] += weight*internal
    assert len(mass) == 8
    for out, weight in mass.items():
        assert weight == F(1, 8)
        assert tuple(x/weight for x in moments[out]) == out+(0,)


@lru_cache(None)
def edges(n):
    return tuple(combinations(range(n), 2))


@lru_cache(None)
def chars(n):
    return {x: tuple(x[i]*x[j] for i, j in edges(n)) for x in signs(n)}


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


@lru_cache(None)
def phi(n, a):
    return max(abs(dot(a, v)) for v in list(chars(n).values())[:2**(n-1)])


def restrict(n, a, keep):
    return tuple(z for z, (i, j) in zip(a, edges(n), strict=True) if i in keep and j in keep)


def all_extensions(n, a, t):
    for new in signs(n*t+comb(t, 2)):
        ai, ni = iter(a), iter(new)
        yield tuple(next(ai) if j < n else next(ni) for _, j in edges(n+t))


@pytest.mark.parametrize("template", [(-1,)*10, (1, -1, -1, 1, -1, 1, -1, 1, -1, -1)])
def test_conditional_compression_enumerated(template):
    # m=3 and two untouched vertices, no conditioning assumptions about the maximizer.
    n = 5
    for edge in (-1, 1):
        weights = {}
        for tail in signs(9):
            weights[(edge,)+tail] = F(2**sum(x == y for x, y in zip(
                tail, template[1:], strict=True)), 3**9)
        assert sum(weights.values()) == 1
        assert sum(v*phi(n, a) for a, v in weights.items()) >= avg(
            phi(3, a) for a in all_extensions(2, (edge,), 1))


@pytest.mark.parametrize("n,t,r", [(4, 1, 2), (3, 2, 1), (5, 1, 3)])
def test_old_vertex_deletion(n, t, r):
    # Gauge the first vertex to all plus, by switching. No family search.
    for tail in signs(comb(n+t-1, 2)):
        a = (1,)*(n+t-1)+tail
        held = range(n, n+t)
        lhs = sum(phi(n+t-r, restrict(n+t, a, keep+tuple(held)))
                  for keep in combinations(range(n), n-r))
        assert lhs*n*(n-1) >= comb(n, r)*(n-r)*(n-r-1)*phi(n+t, a)


def perturbed(n, a, q):
    vals = {b: prod(q if x != y else 1-q for x, y in zip(a, b, strict=True))
            for b in signs(len(a))}
    assert sum(vals.values()) == 1
    return sum(w*phi(n, b) for b, w in vals.items())


@pytest.mark.parametrize("q", [F(1, 7), F(1, 3), F(1, 2)])
def test_template_average(q):
    n = 3
    for a in signs(3):
        old = perturbed(n, a, q)
        full = avg(perturbed(n+1, b, q) for b in all_extensions(n, a, 1))
        mixed = avg(phi(n+1, b) for b in all_extensions(n, a, 1))
        # All order-three templates are equivalent by switches and global sign.
        assert old <= full == mixed
        assert old <= (1-2*q)*phi(n, a)+4*sqrt(q)*n**1.5


def dimension(n, xs):
    for d in range(n, -1, -1):
        for indices in combinations(range(n), d):
            if len({tuple(x[i] for i in indices) for x in xs}) == 2**d:
                return d
    raise ValueError("Empty family")


@pytest.mark.parametrize("n,t", [(3, 2), (4, 1), (5, 1)])
@pytest.mark.parametrize("deficit", [0, 2, 4])
def test_shell_width(n, t, deficit):
    for mask in (0, 5, 11):
        a = tuple(1-2*((mask >> i) & 1) for i in range(comb(n, 2)))
        spins = [x for x, v in chars(n).items() if abs(dot(a, v)) >= phi(n, a)-deficit]
        d = dimension(n, spins)
        assert len(spins) <= sum(comb(n, j) for j in range(d+1))
        increment = avg(phi(n+t, b) for b in all_extensions(n, a, t))-phi(n, a)
        w = avg(max(dot(x*t, row) for x in spins) for row in signs(n*t))
        assert d*lazy_width(t, F(1)) <= w <= increment+deficit
        sq_dist = min(sum((z-v)**2 for z, v in zip(x, y, strict=True))
                      for x, y in combinations(spins, 2))
        assert w >= t*sq_dist/64*min(1, log(len(spins))/(4*w))
        h = min(1, log(len(spins))/(4*w))
        overlap = []
        for row in signs(n*t):
            weights = [exp(h*dot(x*t, row)) for x in spins]
            overlap.append(1-sum(v**2 for v in weights)/sum(weights)**2)
        assert avg(overlap) >= F(1, 8)


@pytest.mark.parametrize("u", [F(1, 1000), F(1, 2), F(3, 4)])
def test_sign_identity(u):
    for j in range(-20, 21):
        z = F(j, 20)
        plus, minus = (z+u)/(1+u*z), (z-u)/(1-u*z)
        variance = 1-(plus**2+minus**2)/2
        ratio = u*(1-u**2*z**2)/((1-u**2)*(1+u**2*z**2))
        assert (plus-minus)/2 == ratio*variance
        assert ratio >= u/(1+u*u)


@pytest.mark.parametrize("n", [4, 289, 65536, 10**8])
def test_cutoff(n):
    for s in range(25):
        threshold = 2**s
        if threshold > n:
            break
        level = 1
        while n*8 > threshold*4**level:
            level += 1
        d = F(n, 4**level)
        assert F(threshold, 32) < d <= F(threshold, 8)
        budget = sum(F(2*j+1, 8)/(j+1)**2.5 for j in range(1, level+1))
        assert threshold*budget+2*d+d/2 < threshold
        assert sum(n >= d*2**i for i in range(2*level+4)) == 2*level+1
