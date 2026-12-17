"""Direct cube checks of the transverse field deletion formulas."""

import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from scripts import transverse_field as model

TABLE = Path(__file__).resolve().parents[1] / "evidence/transverse_field_20261217/table.json"


def board(n, seed):
    rng = np.random.default_rng(seed + 3 * n)
    U = np.triu(rng.choice([-1, 1], (n, n)), 1)
    return U + U.T


def direct(A, T, s):
    n = len(A)
    spins = np.array(list(product((-1, 1), repeat=n)))
    nbr = np.arange(2**n)[:, None] ^ (2 ** np.arange(n - 1, -1, -1))
    adj = np.zeros((len(spins), len(spins)))
    adj[np.arange(len(spins))[:, None], nbr] = 1
    diag = np.zeros(len(spins))
    for i in range(n):
        for j in range(i):
            diag += s * A[i, j] * spins[:, i] * spins[:, j]
    return spins, nbr, np.diag(diag - T * n) + T * adj


@pytest.mark.parametrize("n", range(3, 9))
@pytest.mark.parametrize("temp", [0.18, 0.7, 2.0])
@pytest.mark.parametrize("s", [-1, 1])
def test_threshold(n, temp, s):
    A = board(n, s + 815)
    B = A[1:, 1:]
    _, _, full = direct(A, temp, s)
    x, nbr, H = direct(B, temp, s)
    direct_value = np.linalg.eigvalsh(full)[-1]
    assert_allclose(direct_value, model.top(model.system(A, temp, s)), atol=2e-10)
    eigs, basis = np.linalg.eigh(H)
    u, f = eigs[-1], abs(basis[:, -1])
    gain = direct_value - u
    W = s * (x @ A[0, 1:])
    spectral = basis.T @ (W[:, None] * basis)
    gap = u - eigs
    ell = np.sum(f[:, None] * f[nbr])
    v = (f**2) @ (W**2)
    assert_allclose((W * f) @ ((u * np.eye(len(H)) - H) @ (W * f)), 2 * temp * ell,
                    atol=2e-9)
    for scale in (0.83, 1.17):
        p = gain * scale
        norm = np.linalg.norm(spectral / np.sqrt(
            (p + 2 * temp + gap[:, None]) * (gap[None, :] + p)), ord=2)
        assert (norm >= 1) == (gain >= p)
        if gain < p:
            for z in (0.23, 1.0, 3.1):
                lhs = np.log((f**2) @ np.exp(z * W / np.sqrt(n)))
                rhs = z * (p + temp) / np.sqrt(n) + temp * (n - 1) * (
                    np.sinh(z / np.sqrt(n)) - z / np.sqrt(n))
                assert lhs <= rhs + 2e-10
    diag = temp * (1 + ell / v)
    assert np.hypot(diag, np.sqrt(v)) - diag <= gain + 1e-10


@pytest.mark.parametrize("n,t", [(4, 1), (5, 2), (6, 2), (6, 3), (7, 3), (8, 4)])
@pytest.mark.parametrize("s", [-1, 1])
@pytest.mark.parametrize("T", [0.35, 1.17])
def test_block(n, t, s, T):
    A = board(n, 43)
    _, _, full = direct(A, T, s)
    x, nbr, H = direct(A[t:, t:], T, s)
    values, vecs = np.linalg.eigh(H)
    u, f = values[-1], abs(vecs[:, -1])
    ell = (f[:, None] * f[nbr]).sum()
    w = s * x @ A[t:, :t]
    a = 1.41
    theta = np.arctan(w / a)
    gains = (f**2) @ (w * np.sin(theta) - T * (1 - np.cos(theta)))
    lower = (f**2) @ ((w**2 + T * a) / np.sqrt(w**2 + a**2) - T) - T * ell / (2 * a**2)
    delta = (theta[:, None] - theta[nbr]) / 2
    costs = T * np.sum((f[:, None] * f[nbr])[:, :, None] * (1 - np.cos(delta)), axis=(0, 1))
    assert (gains - costs >= lower - 1e-11).all()

    y = np.array(list(product((-1, 1), repeat=t)))
    phi = np.max(abs((y * (y @ A[:t, :t])).sum(axis=1) / 2))
    amp = f[None, :] * np.sqrt(np.prod((1 + np.sin(theta)[None] * y[:, None]) / 2, axis=2))
    v = amp.ravel()
    assert_allclose(v @ v, 1, atol=2e-10)
    assert v @ full @ v - u >= np.sum(gains - costs) - phi - 1e-9
    if t == 1:
        assert_allclose(v @ full @ v - u, (gains - costs).sum(), atol=1e-10)


@pytest.mark.parametrize("i", range(7))
def test_seven_independent_optimization(i):
    """Check the different outcomes at K=12 by full-spin diagonalization."""
    row = next(d for d in json.loads(TABLE.read_text())["table"] if d["n"] == 7 and d["K"] == 12)
    assert row["chosen"] in (37, 39)
    A = model.matrix([0, 112, 48, 64, 70, 6, 26])
    K = 12

    def full(T):
        return max(np.linalg.eigvalsh(direct(A, T, s)[2])[-1] for s in (-1, 1))

    def derivative(T):
        eps = 1e-6
        return (full(T + eps) - full(T - eps)) / (2 * eps) + K**2 * T**2

    lo, hi = 0.19, 0.21
    assert derivative(lo) < 0 < derivative(hi)
    for _ in range(23):
        mid = (lo + hi) / 2
        if derivative(mid) < 0:
            lo = mid
        else:
            hi = mid
    T = (lo + hi) / 2
    assert_allclose(T, row["temp"], atol=1e-7)
    phi = full(T)
    target = 1.5 * (phi + K**2 * T**3 / 3) / 7
    assert 1.763 < target < 1.764
    keep = np.arange(7) != i
    vals = []
    for s in (-1, 1):
        x, _, H = direct(A[keep][:, keep], T, s)
        eigs, basis = np.linalg.eigh(H)
        u, f = eigs[-1], basis[:, -1]
        w = s * (x @ A[i, keep])
        # Compression on one even (added spin uniform) component
        # and all alternating components, with no parity reduction.
        M = np.block([[np.array([[u]]), (w * f)[None, :]],
                      [(w * f)[:, None], H - 2 * T * np.eye(len(H))]])
        vals.append([u, np.linalg.eigvalsh(M)[-1]])
    sub, projected = np.max(vals, axis=0)
    assert projected - sub < 1.752
    got = row["rows"][i]
    assert_allclose(phi - sub, got["exact_change"], atol=3e-7)
    assert_allclose(projected - sub, got["projected_lower"], atol=3e-7)
    if i != 6:
        assert phi - sub > 1.932
    else:
        assert phi - sub < 0.005
