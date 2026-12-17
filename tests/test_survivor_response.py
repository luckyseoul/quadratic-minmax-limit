"""Finite checks of the shrinkage, correlation and row response notes.

All expectations are over full finite spin sets. Numerical optimization
and quadrature are diagnostics, with no extrapolation in the order.
"""

from itertools import product

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.optimize import brentq, minimize


def spins(n):
    return np.array(list(product((-1.0, 1.0), repeat=n)), dtype=float)


def products(a, n):
    data = spins(n + 1)
    s, x = data[:, 0], data[:, 1:]
    j, k = np.triu_indices(n, 1)
    return x, s, s[:, None] * a * x[:, j] * x[:, k]


def penalty(h, lam, delta):
    """Sum and first two derivatives of k/lambda. None selects fixed."""
    if delta is None:
        return h @ h / (2 * lam), h / lam, np.ones_like(h) / lam
    t = np.minimum(np.minimum(h, 2 - h), 0)
    if np.min(t) <= -delta:
        raise ValueError("outside barrier")
    cost = np.where(t < 0, delta * (t - delta * np.log1p(t / delta)), 0.5 * h**2)
    cost += np.where(h > 2, 2 * (h - 1), 0)
    first = np.where(h < 0, t / (1 + t / delta), h)
    first = np.where(h > 2, 2 - t / (1 + t / delta), first)
    return cost.sum() / lam, first / lam, (1 + t / delta) ** -2 / lam


def tilted(score, temp):
    peak = score.max()
    wt = np.exp((score - peak) / temp)
    return peak + temp * np.log(wt.mean()), wt / wt.sum()


def fit(y, field, temp, lam, delta):
    def evaluate(h):
        price, deriv, curvature = penalty(h, lam, delta)
        value, law = tilted(y @ (1 - h) + field, temp)
        z = law @ y
        centered = y - z
        hessian = np.diag(curvature) + centered.T @ (law[:, None] * centered) / temp
        return price + value, deriv - z, hessian, law

    h = np.zeros(y.shape[1])
    for _ in range(85):
        value, grad, hess, law = evaluate(h)
        if abs(grad).max() < 1e-11:
            return h, value, law, hess
        step = np.linalg.solve(hess, grad)
        for _ in range(50):
            try:
                trial, g, _, _ = evaluate(h - step)
                if trial <= value - 0.15 * (grad @ step) or (
                    trial <= value + 2e-13 and np.linalg.norm(g) < 0.4 * np.linalg.norm(grad)
                ):
                    break
            except ValueError:
                pass
            step *= 0.5
        else:
            raise AssertionError("no descent")
        h = h - step
    raise AssertionError("stationarity")


def lc(z):
    return np.logaddexp(z, -z) - np.log(2)


def kl(p, q):
    return p @ np.log(p / q)


REGIMES = [(1.25, 0.3, None), (1.5, 1.3, 0.2), (0.95, 2.5, 0.2), (2.35, 0.9, 0.15)]


@pytest.mark.parametrize("temp,lam,delta", REGIMES)
@pytest.mark.parametrize("n,seed", [(n, seed) for n in range(4, 10) for seed in (14, 207)])
def test_full_board_vs_marginal(n, seed, temp, lam, delta):
    a = np.random.default_rng(53 * n + seed).choice([-1, 1], n * (n - 1) // 2)
    _, _, full = products(a, n)
    h, J, mu, _ = fit(full, 0, temp, lam, delta)
    x, s, y = products(a[n - 1 :], n - 1)
    # Order x_0 = -1,+1 at fixed s and x_1,...,x_{n-1}.
    rho = mu.reshape(2, 2, -1).sum(axis=1).ravel()
    row = h[: n - 1]
    charge = penalty(row, lam, delta)[0]
    H = temp * lc(x @ (a[: n - 1] * (1 - row)) / temp)
    h1, U1, p1, _ = fit(y, H, temp, lam, delta)
    h0, U0, nu, _ = fit(y, 0, temp, lam, delta)
    assert_allclose(h1, h[n - 1 :], atol=2e-10)
    assert_allclose([J - charge], [U1], atol=2e-10)
    assert_allclose(p1, rho, atol=2e-11)
    d = U1 - U0
    rplus, rminus = d - nu @ H, rho @ H - d
    change = h0 - h1
    r, v = rho @ y, nu @ y
    l1, l0 = (penalty(u, lam, delta)[0] for u in (h1, h0))
    # B_b(v,r) = B_l(h1,h0) by conjugacy.
    plus = l1 - l0 + v @ change + temp * kl(nu, rho)
    minus = l0 - l1 - r @ change + temp * kl(rho, nu)
    assert_allclose([plus, minus], [rplus, rminus], atol=3e-10)
    assert min(rplus, rminus) >= change @ change / (2 * lam) - 3e-10

    def test_fit(w):
        divergence = penalty(h1 + w, lam, delta)[0] - l1 - r @ w
        L = H + y @ w
        t = (rho @ L - L) / temp
        cost = divergence + temp * np.log(rho @ np.exp(t))
        M = t.max()
        coeff = (np.expm1(M) - M) / M**2 if M > 1e-7 else 0.500001
        assert cost <= divergence + temp * coeff * (rho @ (t**2)) + 1e-10
        return cost

    assert_allclose(test_fit(change), rminus, atol=2e-10)
    assert test_fit(0.36 * change) >= rminus - 2e-10
    assert test_fit(np.zeros_like(change)) >= rminus - 2e-10

    grid, weights = np.polynomial.legendre.leggauss(24)
    estimates = np.zeros(2)
    for t, wt in zip((1 + grid) / 2, weights / 2):
        ht, _, law, hess = fit(y, t * H, temp, lam, delta)
        centered = H - law @ H
        pred = np.linalg.solve(temp * hess, y.T @ (law * centered))
        b = law @ (H - y @ pred)
        res = H - b - y @ pred
        q = (y @ pred) * s
        m = np.tanh((y @ (1 - ht)) * s / temp)
        split = (1 - m**2) * (H - b) ** 2 + (q - m * (H - b)) ** 2
        assert_allclose(law @ (res**2), law @ split, atol=3e-10)
        curvature = penalty(ht, lam, delta)[2]
        Q = law @ (res**2) / temp + curvature @ (pred**2)
        estimates += wt * Q * np.array([1 - t, t])
    # The barrier is C^2 with a possible third-derivative jump at zero.
    assert_allclose(estimates, [rplus, rminus], atol=5e-6, rtol=2e-5)


@pytest.mark.parametrize("temp,lam,delta", REGIMES)
@pytest.mark.parametrize("n", [3, 4, 5, 6])
def test_signed_envelope(n, temp, lam, delta):
    g = np.random.default_rng(141 + n)
    edge_count = n * (n - 1) // 2
    a = g.choice([-1, 1], edge_count)
    _, _, y = products(a, n)
    threshold = brentq(lambda u: (1 - u) / lam - np.tanh(u / temp), 0, 1)
    b = g.choice([-1, 1], edge_count) * g.uniform(threshold, 1.1, edge_count)
    b[:3] = threshold * np.array([-0.52, 0.0, 0.81])
    mag = np.maximum(threshold, abs(b))

    def envelope(w):
        M = np.maximum(threshold, abs(w))
        return tilted(y @ w, temp)[0] + penalty(1 - M, lam, delta)[0] + temp * (
            lc(M / temp) - lc(w / temp)
        ).sum()

    weights = np.tanh(b[:3] / temp) / np.tanh(mag[:3] / temp)
    expected = 0
    values = []
    for signs in spins(3):
        w = b.copy()
        w[:3] = threshold * signs
        cost = tilted(y @ w, temp)[0] + penalty(1 - abs(w), lam, delta)[0]
        expected += np.prod((1 + weights * signs) / 2) * np.exp(cost / temp)
        values.append(cost)
    assert_allclose(temp * np.log(expected), envelope(b), atol=2e-11)
    assert min(values) <= envelope(b) + 1e-11

    # All orientations, with signs of first row fixed by switching and
    # the first remaining edge fixed using global negation and switching.
    opt = np.inf
    for tail in spins(max(0, edge_count - n)):
        candidate = np.r_[np.ones(n), tail]
        _, _, Y = products(candidate, n)
        h, j, _, _ = fit(Y, 0, temp, lam, delta)
        if j < opt:
            best_h, best_a, opt = h, candidate, j
    assert (1 - best_h).min() >= threshold - 1e-9
    assert_allclose(envelope(a * best_a * (1 - best_h)), opt, atol=2e-10)
    assert opt <= min(values) + 1e-9

    # Center the exponent as in (7) for one edit of every survivor.
    _, _, Y = products(best_a, n)
    x, _, Y0 = products(best_a[n - 1 :], n - 1)
    row = best_a[: n - 1] * (1 - best_h[: n - 1])
    H = temp * lc(x @ row / temp)
    U1, marginal = tilted(Y0 @ (1 - best_h[n - 1 :]) + H, temp)
    full_val, mu = tilted(Y @ (1 - best_h), temp)
    assert_allclose(U1, full_val, atol=2e-10)
    assert_allclose(marginal, mu.reshape(2, 2, -1).sum(axis=1).ravel(), atol=2e-11)
    r = marginal @ Y0
    u = np.resize(b, len(r))
    M = np.maximum(threshold, abs(u))
    dv = (1 - best_h[n - 1 :]) - u
    price = penalty(1 - M, lam, delta)[0] + temp * (lc(M / temp) - lc(u / temp)).sum()
    shift = price - penalty(best_h[n - 1 :], lam, delta)[0]
    L = H + Y0 @ dv
    via_full = shift - r @ dv + temp * np.log(marginal @ np.exp((marginal @ L - L) / temp))
    direct = tilted(Y0 @ u, temp)[0] - U1 + shift + marginal @ H
    assert_allclose(direct, via_full, atol=2e-10)


@pytest.mark.parametrize("n", [3, 4, 5, 6])
@pytest.mark.parametrize("lam", [0.38, 1.4, 3.0])
def test_hard_primal_dual(n, lam):
    a = np.random.default_rng(72 + n).choice([-1, 1], n * (n - 1) // 2)
    _, _, Y = products(a, n)
    _, _, y = products(a[n - 1 :], n - 1)

    def primal(M):
        e = M.shape[1]
        data = np.column_stack((M, np.ones(M.shape[0])))
        cost = lambda v: v[-1] + v[:-1] @ v[:-1] / (2 * lam)
        result = minimize(cost, np.ones(e + 1), method="SLSQP",
                          jac=lambda v: np.r_[v[:-1] / lam, 1],
                          constraints={"type": "ineq", "fun": lambda v: data @ v - M.sum(axis=1),
                                       "jac": lambda v: data},
                          bounds=[(0, 1)] * e + [(0, None)],
                          options={"ftol": 1e-12, "maxiter": 300})
        assert result.success, result.message
        h = result.x[:-1]
        assert_allclose(np.max(M @ (1 - h)), result.x[-1], atol=2e-9)
        return h, result.fun

    def dual(M):
        def goal(p):
            v = p @ M
            u = np.clip(lam * v, 0, 1)
            return -(v @ (1 - u) + u @ u / (2 * lam)), -M @ (1 - u)

        m = M.shape[0]
        result = minimize(goal, np.ones(m) / m, method="SLSQP", jac=True,
                          bounds=[(0, 1)] * m, options={"ftol": 1e-12, "maxiter": 300},
                          constraints={"type": "eq", "fun": lambda p: p.sum() - 1,
                                       "jac": lambda p: np.ones(m)})
        assert result.success, result.message
        return result.x, -result.fun

    h, whole = primal(Y)
    h0, sub = primal(y)
    p, j = dual(np.unique(Y, axis=0))
    nu, j_sub = dual(np.unique(y, axis=0))
    assert_allclose([whole, sub], [j, j_sub], atol=1e-8)
    assert_allclose(h, np.clip(lam * (p @ np.unique(Y, axis=0)), 0, 1), atol=2e-6)
    h1 = h[n - 1 :]
    phi = np.max(Y @ (1 - h))
    restricted = np.max(y @ (1 - h1))
    gain = restricted + h1 @ h1 / (2 * lam) - sub
    assert gain >= (h1 - h0) @ (h1 - h0) / (2 * lam) - 2e-8
    v = nu @ np.unique(y, axis=0)
    u = np.clip(lam * v, 0, 1)
    gap = (u - h1) @ v + (h1 @ h1 - u @ u) / (2 * lam)
    assert_allclose(phi - restricted + gain, phi - (1 - h1) @ v + gap, atol=1e-8)
    if n == 3 and lam > 1:
        assert_allclose(h, 1, atol=1e-8)
        for target in spins(3) / lam:
            law = np.prod((1 + Y * target) / 2, axis=1) / 2
            assert_allclose(law @ Y, target, atol=1e-11)
