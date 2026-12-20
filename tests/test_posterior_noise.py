"""Small exact and numerical checks of the two posterior comparisons."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.special import xlogy


def cube(d):
    return np.array(list(product((-1, 1), repeat=d)), dtype=np.int64)


def responses(n):
    x = cube(n)
    i, j = np.triu_indices(n, 1)
    return np.vstack([x[:, i] * x[:, j], -x[:, i] * x[:, j]])


def independent(corners, b):
    return ((1 + corners * b) / 2).prod(axis=-1)


@pytest.mark.parametrize("seed", range(10))
def test_mixture_derivative_and_four_board_comparison(seed):
    # Include hard exclusions, deterministic coordinates and a nonconstant potential.
    rng = np.random.default_rng(seed)
    X = cube(6)
    Y = responses(4)
    potentials = rng.integers(-8, 7, size=len(Y))
    potentials[1::4] = -100
    score = X @ Y.T + potentials
    M, win = score.max(axis=1), Y[score.argmax(axis=1)]
    P = rng.random(len(X)) + 0.3
    if seed % 2 == 1:
        P[X[:, 0] > 0] = 0
    P /= P.sum()
    b = P @ X
    b[np.isclose(b, -1)] = -1
    plus, minus = (X == 1), (X == -1)
    grid = np.arange(len(X))
    for e, j in combinations(range(6), 2):
        flip1, flip2 = 1 << (5 - e), 1 << (5 - j)
        indices = np.stack([grid, grid ^ flip1, grid ^ flip2, grid ^ flip1 ^ flip2])
        y = win[indices, e]
        mixed = M - M[grid ^ flip1] - M[grid ^ flip2] + M[grid ^ flip1 ^ flip2]
        assert np.all(np.ptp(y[:, mixed != 0], axis=0) > 0)
        witnesses = (Y[score[indices].argmax(axis=2)] * X[None, :, :]).sum(axis=2)
        witnesses += potentials[score[indices].argmax(axis=2)]
        assert np.all(witnesses >= M - 8)
    # f(t) is degree at most six. Four Gauss nodes integrate f' exactly.
    nodes, weights = np.polynomial.legendre.leggauss(4)
    integral = 0
    for t, weight in zip((nodes + 1) / 2, weights / 2):
        derivative = 0
        other = 0
        means = t * X + (1 - t) * b
        for e in range(6):
            branch = []
            for s in [1, -1]:
                m = means.copy()
                m[:, e] = s
                branch.append(independent(X[None, :, :], m[:, None, :]) @ M)
            g = (branch[0] - branch[1]) / 2
            derivative += P @ ((X[:, e] - b[e]) * g)
            p = P @ plus[:, e]
            if 1e-12 < p < 1 - 1e-12:
                pos, neg = P * plus[:, e], P * minus[:, e]
                other += 2 * p * (1 - p) * ((pos @ g) / p - (neg @ g) / (1 - p))
        assert_allclose(derivative, other, atol=1e-12)
        integral += weight * derivative
    assert_allclose(integral, P @ M - independent(X, b) @ M, atol=1e-12)


@pytest.mark.parametrize("n", [4, 5])
@pytest.mark.parametrize("q", [1 / 8, 1 / 3])
def test_product_cancellation_and_adaptive_fee(n, q):
    i, j = np.triu_indices(n, 1)
    d = len(i)
    X = cube(d)
    Y = responses(n)
    winner = Y[(X @ Y.T).argmax(axis=1)]
    b = np.linspace(-1.0, 0.98, d)
    b[d // 2] = 0
    law = independent(X, b)
    for order in [np.arange(d), np.arange(d - 1, -1, -1), np.arange(1, d, 2)]:
        U = X[:, order].prod(axis=1)
        cov = (law * (U - law @ U)) @ winner
        bound = np.zeros(d)
        mass = 0
        running = 1
        for e in order:
            changed = (np.arange(len(X)) ^ (1 << (d - 1 - e)))
            factor = running * (1 - b[e]**2) / 2
            mass += factor
            bound += factor * (law @ np.abs(winner - winner[changed]))
            running *= abs(b[e])
        assert np.all(np.abs(cov) <= bound + 1e-12)
        assert mass <= 1 - running + 1e-12

    threshold = 1 - 2 * q
    excess = lambda a: np.maximum(0, np.abs(a) - threshold)
    grad = 2 * np.sign(b) * excess(b)
    # Signal picking a row based on the sample and an independent noisy read.
    rows = ((X * (np.arange(d) + 1)).sum(axis=1) % n).astype(int)
    channel = np.eye(n)[rows] * 0.9 + 0.1 / n
    mass = law @ channel
    v = ((channel.T * law) @ X) / mass[:, None]
    live = (i != np.arange(n)[:, None]) & (j != np.arange(n)[:, None])
    linear = (v - b) * grad
    shifts = excess(v)**2 - excess(b)**2
    assert np.all(shifts <= linear + (v - b)**2 + 1e-13)
    assert_allclose(mass @ linear, 0, atol=1e-12)
    cost = mass @ (live * shifts).sum(axis=1)
    J = mass @ ((v - b)**2).sum(axis=1)
    info = law @ xlogy(channel, channel / mass).sum(axis=1)
    assert J <= 2 * info + 1e-12
    incident = ((X - b) * grad) @ (~live).T
    assert_allclose(mass @ (live * linear).sum(axis=1),
                    -law @ (incident * channel).sum(axis=1), atol=1e-12)
    assert cost <= J + law @ np.abs(incident).max(axis=1) + 1e-12


def positive_subsets(odds, k):
    w = {frozenset(s): prod(odds[i] for i in s) for s in combinations(range(len(odds)), k)}
    total = sum(w.values())
    return {s: Q(v, total) for s, v in w.items()}


def nested(odds, k):
    """Construct the monotone coupling at sizes k, k+1 recursively."""
    n = len(odds)
    if k == 0:
        return {(frozenset(), s): w for s, w in positive_subsets(odds, 1).items()}
    first = positive_subsets(odds, k)
    second = positive_subsets(odds, k + 1)
    a = sum(v for s, v in first.items() if n - 1 in s)
    b = sum(v for s, v in second.items() if n - 1 in s)
    assert a <= b
    result = {}
    last = frozenset([n - 1])
    if b < 1:
        for (s, t), v in nested(odds[:-1], k).items():
            result[s, t] = (1 - b) * v
    if a:
        for (s, t), v in nested(odds[:-1], k - 1).items():
            result[s | last, t | last] = a * v
    for s, v in positive_subsets(odds[:-1], k).items():
        result[s, s | last] = (b - a) * v
    return result


@pytest.mark.parametrize("n", range(2, 10))
def test_nested_coupling(n):
    odds = [Q(1 + i**2, n + 2 - i) for i in range(n)]
    for k in range(n):
        first, second = defaultdict(Q), defaultdict(Q)
        for (s, t), v in nested(odds, k).items():
            assert v >= 0 and s < t and len(t - s) == 1
            first[s] += v
            second[t] += v
        assert first == positive_subsets(odds, k)
        assert second == positive_subsets(odds, k + 1)


def query(history, n):
    # Intentionally repeated, empty, overlapping and global products.
    whole = frozenset(range(n))
    if len(history) == 0:
        return whole
    if len(history) == 1:
        return frozenset(range(history[-1] == 1, n, 2))
    if len(history) == 2:
        return whole if history[0] == 1 else frozenset(range(1, n))
    if len(history) == 3 and history[-1] > 0:
        return frozenset() if history[1] == 1 else frozenset(range(2, n))
    return None


def transcript(X):
    h = ()
    while (U := query(h, len(X))) is not None:
        h += (prod(X[i] for i in U),)
    return h


def evaluate(expressions, X):
    return tuple(c * prod(X[i] for i in ids) for c, ids in expressions)


def substitute(expressions, pivot, value, remaining):
    return [(s * value, (j - {pivot}) ^ remaining) if pivot in j else (s, j)
            for s, j in expressions]


def refined(template, q, fixed):
    initial = [(v, frozenset()) if i in fixed else (1, frozenset([i]))
               for i, v in enumerate(template)]
    n = len(template)
    outcomes = defaultdict(Q)
    lost = Q(0)

    def visit(h, expr, free, mass):
        nonlocal lost
        if mass == 0:
            return
        U = query(h, n)
        if U is None:
            lost += mass * (n - len(fixed) - len(free))
            for bits in product((-1, 1), repeat=len(free)):
                X = dict(zip(sorted(free), bits))
                original = evaluate(expr, X)
                assert h == transcript(original)
                w = prod(q if v != template[j] else 1 - q for j, v in X.items())
                outcomes[original] += w * mass
            return
        sign = prod(expr[e][0] for e in U)
        J = frozenset()
        for e in U:
            J ^= expr[e][1]
        while J:
            j = min(J)
            J = J - {j}
            free = free - {j}
            # First mark. Given the other signs the queried product is fair.
            for a in (-1, 1):
                visit(h + (a,), substitute(expr, j, a * sign, J), free, mass * q)
            # Continue on the branch with no mark here.
            sign *= template[j]
            expr = substitute(expr, j, template[j], frozenset())
            mass *= 1 - 2 * q
        visit(h + (sign,), expr, free, mass)

    visit((), initial, frozenset(range(n)) - fixed, Q(1))
    return outcomes, lost


@pytest.mark.parametrize("n", range(3, 10))
@pytest.mark.parametrize("q", [Q(1, 16), Q(1, 3), Q(1, 2)])
@pytest.mark.parametrize("include_fixed", [True, False])
def test_adaptive_products_exact_posterior(n, q, include_fixed):
    template = [1 if i % 3 == 1 else -1 for i in range(n)]
    fixed = frozenset(range(1, n, 4)) if include_fixed else frozenset()
    observed, lost = refined(template, q, fixed)
    direct = {}
    answers = Q(0)
    for x in product((-1, 1), repeat=n):
        if any(x[i] != template[i] for i in fixed):
            continue
        prob = prod(q if x[i] != template[i] else 1 - q for i in range(n) if i not in fixed)
        direct[x] = prob
        answers += prob * len(transcript(x))
    assert observed == direct
    assert sum(observed.values()) == 1
    assert lost <= answers / (2 * q)
