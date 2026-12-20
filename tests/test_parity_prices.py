"""Finite checks for exponential tilting and prices in product decision trees."""

from itertools import product

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.special import logsumexp

from test_posterior_noise import cube, independent, responses, transcript


@pytest.mark.parametrize("seed", range(12))
def test_log_moment_for_correlated_pivots(seed):
    """Include a constant, highly overlapping parity supports and biased signs."""
    rng = np.random.default_rng(seed)
    d, lost = 6, 4
    b = rng.uniform(-0.98, 0.98, d + lost)
    w = rng.uniform(-1.0, 1.0, d + lost)
    x = cube(d)
    signs = np.array(list(product((-1, 1), repeat=lost)))
    for mask in (np.arange(d), np.arange(1, d), np.arange(1)):
        overlap = x[:, mask].prod(axis=1)
        extra = np.stack((x[:, 0], overlap, x[:, -1] * overlap, np.ones(len(x))), axis=1)
        coords = np.concatenate((np.broadcast_to(x, (len(signs), *x.shape)),
                                 signs[:, None] * extra), axis=2)
        p = independent(x, b[:d])
        u = (coords - b) @ w
        center = u @ p
        for theta in (-3.0, -0.05, -0.0002, 0.0001, 0.1, 2.0):
            moment = logsumexp(theta * u, b=p, axis=1)
            vals = theta * w
            norm = np.log(np.cosh(vals) + b * np.sinh(vals)) - vals * b
            assert np.all(moment >= norm.sum() + theta * center - 2.5 * theta**2 * lost - 1e-13)
            # Check the derivative estimate by direct differentiation.
            v = x @ w[:d]
            weights = p * np.exp(theta * v - np.max(theta * v))
            weights /= weights.sum()
            derivative = ((v - weights @ v) * weights) @ extra
            assert np.max(np.abs(derivative)) <= 2.0 + 1e-12


@pytest.mark.parametrize("q", [0.05, 0.25, 0.5])
@pytest.mark.parametrize("seed", range(6))
def test_price_advantage_from_adaptive_questions(q, seed):
    """Evaluate the exact tree law and both projections on ten input signs."""
    rng = np.random.default_rng(seed)
    x = cube(10)
    b = (1 - 2 * q) * rng.choice([-1, 1], size=10)
    p = independent(x, b)
    assert_allclose(p.sum(), 1.0)
    y = responses(4)
    expenses = []
    for _ in range(6):
        board = x[:, rng.choice(10, 6, replace=False)] * rng.choice([-1, 1], 6)
        potential = rng.integers(-4, 5, size=len(y))
        expenses.append((board @ y.T + potential).max(axis=1))
    g = np.stack(expenses, axis=1)
    c = p @ g
    w = (g.T * p) @ (x - b) / (1 - b**2)
    direct = []
    for j in range(10):
        u = x[:, j] == 1
        direct.append((p[u] @ g[u] / p[u].sum() - p[~u] @ g[~u] / p[~u].sum()) / 2)
    assert_allclose(w, np.stack(direct, axis=1), atol=1e-13)
    proj = (x - b) @ w.T
    residual = g - c - proj
    assert_allclose(p @ residual, 0, atol=1e-13)
    assert_allclose((p[:, None] * x).T @ residual, 0, atol=1e-13)
    answers = [transcript(row.tolist()) for row in x]
    d = p @ np.array([len(a) for a in answers])
    z = np.array([answers.index(a) for a in answers])
    for cost in (g, proj, -proj):
        act = np.empty(len(x), dtype=int)
        for leaf in set(z):
            select = z == leaf
            act[select] = np.argmin(p[select] @ cost[select])
        hist = np.bincount(act, weights=p)
        entropy = max(0, -np.sum(hist[hist > 0] * np.log(hist[hist > 0])))
        radius = np.ptp(w, axis=0).max() / 2
        delta = p @ proj[np.arange(len(x)), act]
        assert abs(delta) <= radius * np.sqrt(5 * entropy * d / q) + 1e-12
    # Every nonempty query. Compute its exact covariance with the linear
    # projection both ways, also at zero means.
    subsets = 1 << np.arange(10)
    for first in range(1, 1024, 64):
        members = (np.arange(first, min(first + 64, 1024))[:, None] & subsets) > 0
        values = 1 - 2 * (((x < 0).astype(int) @ members.T.astype(int)) % 2)
        exact = (values.T * p) @ proj
        moments = np.where(members, b, 1)
        source = np.stack([np.delete(moments, j, axis=1).prod(axis=1) for j in range(10)], axis=1)
        assert_allclose(exact, (members * source * (1 - b**2)) @ w.T, atol=1e-13)
