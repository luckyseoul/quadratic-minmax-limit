"""Finite checks for the uniform field formula. No asymptotic proof here."""

import itertools
import math

import numpy as np
import pytest


def board(n):
    rng = np.random.default_rng(n + 890)
    b = np.triu(rng.choice([-1, 1], (n, n)), 1)
    return b + b.T


def channel(a):
    n = len(a)
    v = np.array(list(itertools.product((-1, 1), repeat=n)))
    orientation = np.repeat([-1, 1], len(v))
    x = np.tile(v, (2, 1))
    f = orientation[:, None] * x * (x @ a)
    scale = f.sum(axis=1).max()
    return x, orientation, scale / 2, f / scale, 1 - f.sum(axis=1) / scale


def ylogy(y):
    return y * np.log(np.where(y > 0, y, 1))


def info(g, w):
    return w @ ylogy(g).sum(axis=1) - ylogy(w @ g).sum()


def divergence(g, u):
    return (ylogy(g) - g * np.log(u) - g + u).sum(axis=1)


@pytest.mark.parametrize("n", (3, 5, 7, 8))
def test_radius_identity_and_split(n):
    _, _, _, f, d = channel(board(n))
    g = f.clip(min=0)
    w = np.exp(-d * 4)
    w /= w.sum()
    u = np.arange(1, n + 1) / n**2
    j = info(g, w)
    assert 0 <= j <= 17
    assert w @ divergence(g, u) == pytest.approx(j + divergence(w[None, :] @ g, u)[0])
    far = d > 0.41
    rho = w[far].sum()
    conditional = 0
    for mask in (far, ~far):
        b = w[mask].sum()
        conditional += b * info(g[mask], w[mask] / b)
    assert 0 <= j - conditional <= -4 * ylogy(np.array([rho, 1 - rho])).sum()


@pytest.mark.parametrize("n", (4, 6, 8))
def test_truncated_moment_allocation(n):
    a = board(n)
    x, s, phi, f, d = channel(a)
    g = f.clip(min=0)
    w = np.exp(-d * 45)
    w /= w.sum()
    mean = w @ g
    ratios = np.divide(g, mean, out=np.zeros_like(g), where=(mean > 0))
    for p in (128.0, 4096.0, 65536.0):
        r = (np.minimum(p**12, ratios) + p**-12) / (1 + p**-12)
        assert (w @ r <= 1 + 1e-12).all()
        assert (r[f < 0] <= 1).all()
        loss = w @ (g * np.log(r)).sum(axis=1)
        assert loss >= info(g, w) - 8 * p**-6 - 4 * p**-12 - 1e-12
        plays = x * np.exp(np.log(r) / p)
        energies = s * (plays * (plays @ a)).sum(axis=1) / (2 * phi)
        linear = 1 - d + (2 / p) * (f * np.log(r)).sum(axis=1)
        # Explicit bound for this finite check via the row sum norm.
        t = abs(np.log(r)).max() / p
        rem = t**2 * math.exp(2 * t) * n * (n - 1) / phi
        assert np.max(abs(energies - linear)) <= rem
        assert w @ energies >= 1 - w @ d + (2 / p) * info(g, w) - rem - 1e-12


@pytest.mark.parametrize("n", (4, 5, 6, 7, 8))
def test_two_vertex_selection(n):
    a = board(n)
    x, s, phi, _, d = channel(a)
    k = d.argmin()
    b = np.ones((n + 2, n + 2), dtype=int) - np.eye(n + 2, dtype=int)
    b[:n, :n] = s[k] * a * np.outer(x[k], x[k])
    z, t, score, f, loss = channel(b)
    assert score == phi + 2 * n + 1
    exact = loss == 0
    assert exact.sum() == 2
    assert (t[exact] == 1).all()
    assert (abs(z[exact].sum(axis=1)) == n + 2).all()
    assert np.array_equal(f[exact][0], f[exact][1])
    assert (f[exact] >= 0).all()


def test_cycle_profiles():
    k = np.arange(5)
    c = np.where(np.isin((k[:, None] - k) % 5, [1, 4]), 1, -1) + np.eye(5, dtype=int)
    y = np.array(list(itertools.product((-1, 1), repeat=5)))
    energy = ((y @ c) * y).sum(axis=1)
    rotations = np.array([np.roll([-1, -1, 1, 1, 1], j) for j in k])
    assert energy.max() == 8
    assert set(map(tuple, y[energy == 8])) == set(map(tuple, np.vstack([rotations, -rotations])))
    fields = (rotations @ c) * rotations
    assert fields[0].tolist() == [2, 2, 0, 4, 0]
    lam = 1 / 100
    u = (1 - 21 * lam / 5 + 2 * lam * fields) / (1 - lam)
    assert np.allclose(u.mean(axis=0), 1)
    assert np.allclose(u.mean(axis=1), 1)
    radius = ylogy(u[0]).mean()
    assert radius > 0
    assert np.allclose(divergence(u / 5, np.ones(5) / 5), radius)
    assert info(u / 5, np.ones(5) / 5) == pytest.approx(radius)
