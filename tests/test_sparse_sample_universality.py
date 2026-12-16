"""Finite checks of the sparse sample proof. No asymptotic claims are tested."""
from cmath import exp as phase
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, cos, cosh, exp, isclose, log, prod, sqrt

import pytest


def board(n, seed):
    a = [[0]*n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        seed = (1664525*seed+1013904223) % (1 << 32)
        a[i][j] = a[j][i] = 1 if seed >> 31 else -1
    return a


def spins(n):
    return list(product((-1, 1), repeat=n))


def fields(a, x):
    return [sum(u*v for u, v in zip(row, x)) for row in a]


def score(a, x):
    return sum(u*v for u, v in zip(x, fields(a, x))) // 2


@pytest.mark.parametrize("n", [5, 6, 7])
@pytest.mark.parametrize("level", [0.0, 0.35, 0.8, 2.1])
def test_skip_and_restore(n, level):
    a = board(n, 153)
    k = 4
    b = [1.2, -1.3, 0.55, -0.6]
    # The Frobenius norm provides an explicit upper bound on the operator norm.
    d = sqrt(n-1)
    for order in permutations(range(n), k):
        u = [1]*n
        accepted = 1
        skipped = []
        for j, t in zip(order, b):
            z = sum(r*row[j] for r, row in zip(u, a))/n
            if abs(z) > level/sqrt(k):
                skipped.append((j, t))
                continue
            u = [r*phase(1j*t*row[j]/sqrt(k)) for r, row in zip(u, a)]
            accepted *= cos(t/sqrt(k))
        avg = sum(u)/n
        assert abs(avg-accepted) <= max(map(abs, b))*level+sum(t*t for t in b)/(2*k*n)+1e-12
        restored = sum(r*phase(1j*sum(t*row[j] for j, t in skipped)/sqrt(k))
                       for r, row in zip(u, a))/n
        assert abs(restored-avg) <= d*sqrt(sum(t*t for _, t in skipped)/k)+1e-12
        independent = sum(phase(1j*sum(t*s for t, s in zip(b, x))/sqrt(k))
                          for x in spins(k))/2**k
        assert abs(independent-prod(cos(t/sqrt(k)) for t in b)) < 1e-12
        assert abs(accepted-independent) <= sum(t*t for _, t in skipped)/(2*k)+1e-12


@pytest.mark.parametrize("n", [3, 4, 5, 6])
@pytest.mark.parametrize("penalty", [0, 1, 3])
def test_penalized_split(n, penalty):
    a = board(n, n)
    xs = spins(n)
    best, winner = max((sum(max(0, abs(h)-penalty) for h in fields(a, x)), x)
                       for x in xs)
    u = [int(h > penalty)-int(h < -penalty) for h in fields(a, winner)]
    test = optimum = 0
    for color in xs:
        rows = [i for i, c in enumerate(color) if c == 1]
        cols = [i for i, c in enumerate(color) if c == -1]

        def h(i, x):
            return sum(a[i][j]*x[j] for j in cols)

        # Double the rectangular score so the half penalty stays integral.
        test += sum(2*u[i]*h(i, winner)-penalty*abs(u[i]) for i in rows)
        optimum += max(sum(max(0, 2*abs(h(i, x))-penalty) for i in rows) for x in xs)
    assert best*2**n == 2*test <= 2*optimum


@pytest.mark.parametrize("n", [3, 4, 6])
@pytest.mark.parametrize("theta", [0.25, 1.4])
@pytest.mark.parametrize("s", [-1, 1])
def test_actual_row_telescope(n, theta, s):
    host = board(n, n+17)
    fair = board(n, 73)
    xs = spins(n)

    def pressure(a):
        return log(sum(exp(s*theta*score(a, x)/sqrt(n)) for x in xs)/len(xs))

    change = 0
    for i in range(n):
        base = [[0 if i in (j, k) else (host if max(j, k) < i else fair)[j][k]
                 for k in range(n)] for j in range(n)]
        w = [exp(s*theta*score(base, x)/sqrt(n)) for x in xs]

        def gain(row):
            h = [abs(sum(v*y for v, y in zip(row, x)))/sqrt(n) for x in xs]
            tilted = [v*cosh(theta*t) for v, t in zip(w, h)]
            raw = sum(tilted)
            cut = sum(v*cosh(theta*min(t, 0.5)) for v, t in zip(w, h))
            bound = theta*sum(v*max(0, t-0.5) for v, t in zip(tilted, h))/raw
            assert -1e-12 <= log(raw/cut) <= bound+1e-12
            return log(raw/sum(w))

        change += gain(host[i][:i]+fair[i][i:])-gain(fair[i])
    assert isclose(change, pressure(host)-pressure(fair), abs_tol=1e-12)


@pytest.mark.parametrize("n", [3, 4, 5, 6])
@pytest.mark.parametrize("seed", [21, 244])
def test_exceptional_rows(n, seed):
    a = board(n, seed)
    for mask in product((0, 1), repeat=n):
        data = []
        for x in spins(n):
            u = [m*y for m, y in zip(mask, x)]
            loss = score(a, x)-score(a, [y-v for y, v in zip(x, u)])
            f = fields(a, x)
            assert loss == sum(v*h for v, h in zip(u, f))-score(a, u)
            data.append((abs(loss), sum(m*abs(h) for m, h in zip(mask, f))))
        assert max(v for v, _ in data) <= 2*max(b for _, b in data)


@pytest.mark.parametrize("n,k", [(6, 3), (9, 2), (10, 4), (15, 2), (16, 3)])
def test_sparse_entropy_chain(n, k):
    p = Q(k, n)
    law = [set(c) for c in combinations(range(n), k) if 0 in c or sum(c) % 5 == 0]
    entropy = -log(len(law))-k*log(p)-(n-k)*log(1-p)
    cost = Q(0)
    chain = 0
    for i in range(n):
        groups = {}
        for c in law:
            groups.setdefault(tuple(sorted(j for j in c if j < i)), []).append(i in c)
        for group in groups.values():
            a = Q(sum(group), len(group))
            mass = Q(len(group), len(law))
            kl = sum(float(x)*log(x/y) for x, y in [(a, p), (1-a, 1-p)] if x)
            assert kl+1e-12 >= (a-p)**2/(2*(a+p))
            chain += float(mass)*kl
            cost += mass*abs(a-p)
    assert isclose(chain, entropy, abs_tol=1e-12)
    assert cost**2 <= 4*k*entropy+1e-12
    masses = [comb(n, j)*p**j*(1-p)**(n-j) for j in range(n+1)]
    assert masses[k] == max(masses)
