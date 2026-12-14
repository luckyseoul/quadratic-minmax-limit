"""Exact finite identities for the random-restriction comparison."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

import pytest


@cache
def walk(l, h, b):
    # Direct binomial sums. The potential includes the present time.
    if l == 0:
        return F(0)
    return sum(F(comb(j, k), 1 << j) * min(abs(h+2*k-j), b)
               for j in range(l) for k in range(j+1))


def matrix(n, values):
    a = [[0]*n for _ in range(n)]
    for (i, j), s in zip(combinations(range(n), 2), values, strict=True):
        a[i][j] = a[j][i] = s
    return a


def energy(a, spins):
    return sum(a[i][j]*spins[i]*spins[j] for i, j in combinations(spins, 2))


def maxima(a, subset):
    scores = [energy(a, dict(zip(subset, values, strict=True)))
              for values in product((-1, 1), repeat=len(subset))]
    return max(scores), -min(scores)


@pytest.mark.parametrize("b", [F(1, 3), F(3, 2), 9])
def test_walk_recursion(b):
    for h, l in product(range(-7, 8), range(1, 8)):
        p, m = walk(l-1, h+1, b), walk(l-1, h-1, b)
        assert (p+m)/2 == walk(l, h, b)-min(abs(h), b)
        assert abs(p-m) <= 2*(l-1)


def check_path(a, s, t, b):
    n = len(a)
    phi = max(maxima(a, tuple(range(n))))

    def explore(spins):
        ids = sorted(set(range(n))-set(spins))
        l, r = t-len(spins), len(ids)
        if not l:
            return s*energy(a, spins)
        h = {i: sum(a[i][j]*spin for j, spin in spins.items()) for i in ids}
        f = {i: min(abs(h[i]), b) for i in ids}
        p = {i: walk(l, h[i], b)-f[i] for i in ids}
        g = {i: (walk(l-1, h[i]+1, b)-walk(l-1, h[i]-1, b))/2 for i in ids}
        d = {v: F(sum(a[i][v]*g[i] for i in ids), r-1) for v in ids}
        current = s*energy(a, spins) + sum(walk(l, h[i], b) for i in ids)/r
        mean = F(sum(f.values()), r)
        rem = sum(p.values())/r
        bounds = []
        terminal = 0
        for v in ids:
            dot = s*h[v]+d[v]
            following = {**spins, v: (1 if dot >= 0 else -1)}
            new = s*energy(a, following) + sum(
                walk(l-1, h[i]+following[v]*a[i][v], b) for i in ids if i != v
            )/(r-1)
            assert new-current == abs(dot)-mean+(rem-p[v])/(r-1)
            z = f[v]-mean+(rem-p[v])/(r-1)-min(abs(d[v]), b)
            assert new-current >= z
            bounds.append(z)
            terminal += explore(following)
        assert max(bounds)-min(bounds) <= 3*b
        assert sum(bounds) >= -F(4*phi*(l-1), r-1)
        return F(terminal, r)

    value = explore({})
    drift = 4*phi*sum(F(t-j-1, (n-j)*(n-j-1)) for j in range(t))
    ceiling = sum(maxima(a, block)[int(s < 0)]
                  for block in combinations(range(n), t))
    assert walk(t, 0, b) - drift <= value <= F(ceiling, comb(n, t))


@pytest.mark.parametrize("s,b", list(product((-1, 1), (F(4, 5), F(5, 2), 12))))
def test_all_arrivals(s, b):
    for signs in product((-1, 1), repeat=6):
        check_path(matrix(4, signs), s, 3, b)
    cycle = [[0 if i == j else (1 if (i-j) % 5 in (1, 4) else -1)
              for j in range(5)] for i in range(5)]
    check_path(cycle, s, 4, b)


def test_walk_probability_constants():
    # pi < 22/7. The sum through degree 12 is a lower bound for exp(8).
    from math import factorial
    assert F(4, 9)*F(7, 11) > F(531, 1000)**2
    exp_lower = sum(F(8**j, factorial(j)) for j in range(13))
    assert 1/(2*exp_lower) < F(2, 10000)
    drift = F(2, 100)/(1-F(1, 10000))**2
    assert F(531, 1000)-F(2, 10000)-F(4, 1000)-drift > F(505, 1000)
    assert 2*F(3, 1000)**2/(9*4**2) >= F(1, 10**7)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_flip_affinity(n):
    # beta = log 2. Every unnormalized weight and every geometric
    # mean across a one-spin flip is rational.
    two = F(2)
    for values in product((-1, 1), repeat=comb(n, 2)):
        a = matrix(n, values)
        vertices = set(range(n))
        full = total = F(0)
        deleted = [F(0)]*n
        affinity = [F(0)]*n
        sech = [F(0)]*n
        fields = [F(0)]*n
        for s, x in product((-1, 1), product((-1, 1), repeat=n)):
            state = dict(enumerate(x))
            q = s*energy(a, state)
            wt = two**q
            full += wt
            total += q*wt
            for i in vertices:
                h = sum(a[i][j]*x[j] for j in vertices)
                flipped = s*energy(a, {**state, i: -x[i]})
                assert (q+flipped) % 2 == 0
                affinity[i] += two**((q+flipped)//2)
                deleted[i] += two**(s*energy(a, {j: x[j] for j in vertices-{i}}))
                sech[i] += 2*wt/(two**h+two**(-h))
                fields[i] += wt*h*(two**h-two**(-h))/(two**h+two**(-h))
        assert sum(fields) == 2*total
        assert sech == deleted == affinity
        assert all(0 < d <= full for d in deleted)
