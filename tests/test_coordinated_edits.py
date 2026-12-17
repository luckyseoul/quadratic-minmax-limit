"""Checks for coordinated edits, complete pairs and attachment to an arbitrary board.

These are finite calculations. In the attachment test the conditional fields and
sign variables are small enough to sum over exactly, so no asymptotic error estimates are assumed.
"""

from fractions import Fraction
from itertools import combinations, product

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.special import logsumexp


def spins(n):
    return np.array(list(product((-1, 1), repeat=n)))


def disjoint(groups, V):
    yield ()
    for i, P in enumerate(groups):
        if P <= V:
            for tail in disjoint(groups[i + 1 :], V - P):
                yield (P,) + tail


def law(groups, t, n):
    edges = frozenset(range(n))
    result = {}
    for I in disjoint(groups, edges):
        mass = Fraction(1)
        free = edges
        for P in I:
            mass *= t[P]
            free -= P
        poly = Fraction(0)
        for J in disjoint(groups, free):
            v = Fraction(1)
            for P in J:
                v *= -t[P]
            poly += v
        assert poly > 0
        result[I] = mass * poly
    assert sum(result.values()) == 1
    for I in result:
        target = Fraction(1)
        for P in I:
            target *= t[P]
        assert sum(w for J, w in result.items() if set(I) <= set(J)) == target
    return result


@pytest.mark.parametrize("n", range(3, 7))
@pytest.mark.parametrize("T", [0.6, 2.0, 4.75])
@pytest.mark.parametrize("kind", ("pairs", "triples", "four"))
def test_polynomial(n, T, kind):
    L = {"pairs": 2, "triples": 3, "four": 4}[kind]
    allowed = [frozenset(g) for k in range(1, L + 1) for g in combinations(range(n), k)]
    limit = Fraction(1, 4) if L == 2 else Fraction(1, 2 * L) * Fraction(2 * L - 1, 2 * L) ** (L - 1)
    t = {P: limit / sum(0 in Q for Q in allowed) for P in allowed}
    weights = law(allowed, t, n)
    mag = np.arange(n) / n + 0.64
    Y = spins(n)
    d = {}
    for P in allowed:
        v = sorted(P)
        if len(P) == 2 and L == 2:
            d[P] = -mag[v].sum() * Y[:, v].sum(axis=1) / T
        else:
            d[P] = -2 * Y[:, v] @ mag[v] / T
    z = sum(float(w) * np.exp(sum(d[P] for P in I)) for I, w in weights.items())
    q = {P: np.expm1(d[P]) for P in allowed}
    cost = np.zeros(len(Y))
    for P, Q in combinations(allowed, 2):
        if P & Q:
            cost += 8 * float(t[P] * t[Q]) * np.maximum(-q[P] * q[Q], 0)
    if L == 2:
        assert np.max(cost) == 0
    major = sum(np.log1p(float(t[P]) * q[P]) for P in allowed)
    assert np.all(np.log(z) <= major + cost + 1e-10)
    # Tangents including nonzero anchors.
    for P in allowed:
        v = float(t[P])
        u = 0.77 * v
        tangent = np.log1p(u * q[P]) + (v - u) * q[P] / (1 + u * q[P])
        assert np.all(np.log1p(v * q[P]) <= tangent + 1e-11)


@pytest.mark.parametrize("T", [8.0, 40.0, 80.0, 400.0])
@pytest.mark.parametrize("swap", [-1, 1])
def test_five_spin_moment(T, swap):
    a, b = (0.75, 0.25) if swap == 1 else (0.25, 0.75)
    # Parameter u,v chosen without rounding to isolate the second coefficients.
    x = spins(5)
    J = x[:, 0]
    p = np.prod((1 + x * np.array([0.0, a, a, b, b])) / 2, axis=1)
    w = x[:, 1:] * np.array([1, 1, -1, -1])
    H = w.sum(axis=1)
    S = np.column_stack([w[:, j] + w[:, k] for j in (0, 1) for k in (2, 3)])
    assert_allclose(p @ (S * (H[:, None] - S)), 0.25)
    assert_allclose(p @ H**2, 3.75)
    assert_allclose((p @ (w * (H[:, None] - w))).mean(), -1 / 16)
    tilted = p * np.exp(J * H / T)
    tilted /= tilted.sum()
    R = np.expm1(-2 * J[:, None] * S / T).sum(axis=1)
    value = -T**2 * np.log(tilted @ np.exp(R / 32)) / 5
    assert value > 0
    assert abs(value - 17 / 2560) < 0.15 / T**2


@pytest.mark.parametrize("g,delta,T", [(4, 0.5, 16), (8, 0.25, 40), (8, 0.1, 80)])
@pytest.mark.parametrize("old", [1, 2, 3, 4])
@pytest.mark.parametrize("orientation", [-1, 1])
def test_attachment(g, delta, T, old, orientation):
    # Sum the annealed signs for the conditional odds at one pair,
    # keeping two inactive neighbors. Compare with both formulas.
    H = 2 * g / T
    ell = int(2 * np.ceil(T * np.log(g / delta) / 4))
    columns = np.array([2] * old + [4, 4])
    coeff = spins(old + 2)
    field = coeff @ columns / T
    F = 2 * orientation * ell / T + field
    active = np.exp(1 / T) * np.cosh(H)
    inactive = np.exp(-1 / T) * np.cosh(F)
    expected = np.exp(2 / T) * np.cosh(H) / (
        np.cosh(2 * ell / T) * np.cosh(2 / T) ** old * np.cosh(4 / T) ** 2)
    assert_allclose(active / inactive.mean(), expected, atol=1e-12)
    p = active / (active + inactive)
    law = (active + inactive) / (active + inactive).sum()
    assert_allclose(law @ p, expected / (1 + expected))
    assert np.all(active / inactive <= 4 * delta / g * np.exp(abs(field)))

    # Moment at arbitrary states of the g tested clique sites. Conditional
    # on the other spins there are just two signs for an active site.
    X = spins(g)
    theta = 1 / 8
    h = 2 * X.sum(axis=1) / T
    z = theta * np.sinh(4 / T) * X.sum(axis=1)
    q = np.expm1(-4 * X[:, :, None] * np.array([1, -1]) / T).sum(axis=1)
    weight = h[:, None] * np.array([1, -1])
    lhs = logsumexp(weight + theta * q, axis=1) - logsumexp(weight, axis=1)
    rhs = theta * g * (np.cosh(4 / T) - 1) + np.log(np.cosh(h - z) / np.cosh(h))
    assert_allclose(lhs, rhs, atol=3e-13)
    assert lhs[-1] < -0.08 * H**2


@pytest.mark.parametrize("r", range(1, 11))
@pytest.mark.parametrize("variance", [0.0, 0.6, 1.0])
def test_active_ferromagnet(r, variance):
    T = 34 * r
    x = spins(r)
    h = 2 / T
    y = h * np.linspace(1 - 0.5 * variance, 1, r)
    score = 2 * (x.sum(axis=1) ** 2 - r) / T + x @ y
    wt = np.exp(score - logsumexp(score))
    m = wt @ x
    assert np.all(m >= np.tanh(y) + (y.sum() - y) / (2 * T) - 1e-10)
    assert np.all(m <= 8 * h / 7)
    score = 2 * (x.sum(axis=1) ** 2 - r) / T + x.sum(axis=1) * h
    theta = 1 / 16
    z = theta * np.sinh(2 * h)
    for d in range(r + 1):
        q = np.expm1(-2 * h * x[:, :d]).sum(axis=1)
        lhs = logsumexp(score + theta * q) - logsumexp(score)
        rhs = d * z**2 / 2 - z * h * d * (d - 1) / (4 * T)
        assert lhs <= rhs + 1e-10


@pytest.mark.parametrize("seed", range(12))
def test_full_construction_conditioned(seed):
    # Independent small complete board. Sum every spin on the two aligned
    # cliques, the arbitrary old signing and the two added pairs.
    rng = np.random.default_rng(301 + seed)
    T = 3.15
    k, g, old = 8, 4, 3
    n = 2 * k + old + 4
    B = np.zeros((n, n), dtype=int)
    xi = np.tile([1, -1], k // 2)
    b = np.array([1] * 6 + [-1, -1])
    c = np.array([1] * 7 + [-1])
    for i in range(n):
        for j in range(i + 1, n):
            if j < k:
                entry = xi[i] * xi[j]
            elif i < k and j < 2 * k + old:
                entry = B[i - 1, j] if i % 2 else rng.choice([1, -1])
            elif j < 2 * k:
                entry = 1
            elif i < 2 * k and j < 2 * k + old:
                entry = -B[i - 1, j] if i % 2 else rng.choice([1, -1])
            elif j < 2 * k + old:
                entry = rng.choice([1, -1])
            elif i < k:
                entry = xi[i] * b[i]
            elif i < 2 * k:
                entry = c[i - k] * (-1) ** ((j - n) % 2)
            elif i < n - 4:
                entry = rng.choice([1, -1]) if (j - n) % 2 == 0 else -B[i, j - 1]
            elif (i - n) // 2 == (j - n) // 2:
                entry = 1
            else:
                entry = (-1) ** (i + j + seed)
            B[i, j] = B[j, i] = entry
    assert np.all(abs(B) == 1 - np.eye(n))
    state = spins(2 + old + 4)
    x = np.column_stack([state[:, 0, None] * xi, np.repeat(state[:, 1, None], k, axis=1), state[:, 2:]])
    logp = (x * (x @ B)).sum(axis=1) / (2 * T)
    wt = np.exp(logp - logsumexp(logp))
    for i in (n - 4, n - 2):
        p = wt @ (x[:, i] == x[:, i + 1])
        for j in range(g):
            pair = x[:, j, None] * x[:, i:i + 2] * B[j, i:i + 2]
            assert_allclose(wt @ pair, p * np.tanh(2 * g / T), atol=3e-13)
