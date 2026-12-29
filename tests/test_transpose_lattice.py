"""Focused checks on the orthogonal two-layer proof. No bound on the full game."""

from fractions import Fraction as Q
from itertools import product

import numpy as np
import pytest


def _basis(p):
    residues = {i * i % p for i in range(1, p)}
    c = np.ones((p + 1, p + 1), dtype=np.int64)
    for i in range(p):
        for j in range(p):
            c[i, j] = 0 if i == j else (1 if (i - j) % p in residues else -1)
    c[p, p] = 0
    return c


def _layers(g):
    d, e = g
    return np.stack((d.T + e.T, d.T - e.T))


@pytest.mark.parametrize("prime", [5, 13, 17, 29])
def test_involution_and_edge_entries(prime):
    rng = np.random.default_rng(prime)
    q = prime + 1
    c = _basis(prime)
    np.testing.assert_array_equal(c @ c.T, prime * np.eye(q))
    u = np.stack([
        c[rng.permutation(q)][:, rng.permutation(q)]
        * rng.choice([-1, 1], (q, 1)) * rng.choice([-1, 1], (1, q))
        for _ in range(2 * q)
    ]).reshape(2, q, q, q)
    v = u + (u == 0) * rng.choice([-1, 1], u.shape)
    x = rng.integers(-1, 2, (2, q, q))
    z = rng.integers(-1, 2, (2, q, q))
    g = np.einsum("aijk,aik->aij", u, x)
    np.testing.assert_array_equal(_layers(_layers(g)), 2 * g)
    assert np.sum(g * _layers(z)) == np.sum(z * _layers(g))
    assert np.sum(g * g) == prime * np.sum(x * x)
    signs = np.array([[1, 1], [1, -1]])
    full = np.einsum("ab,aijk,bjim->aikbjm", signs, v, v).reshape(2*q*q, 2*q*q)
    np.testing.assert_array_equal(full, full.T)
    assert np.all(np.abs(full) == 1)
    vec = x.ravel()
    d = np.einsum("aijk,aik->aij", v, x)
    score = vec @ full @ vec
    assert score == np.sum(d * _layers(d))
    np.fill_diagonal(full, 0)
    assert abs(score - vec @ full @ vec) <= np.sum(x * x)
    actual = (vec @ full @ vec) / (np.sqrt(2) * q)
    approx = np.sum(g * _layers(g)) / (np.sqrt(2) * prime)
    assert abs(actual - approx) <= 6 * (vec @ vec) / np.sqrt(q)


@pytest.mark.parametrize("seed", [3, 7, 9, 15, 18, 50])
def test_cubic_residual_comparison(seed):
    rng = np.random.default_rng(seed)
    n = 9
    eps = np.array(list(product([-1, 1], repeat=n)), dtype=np.int64)
    for _ in range(8):
        a = rng.integers(-4, 5, n)
        den = int(np.ceil(np.linalg.norm(a))) or 1
        z = eps @ a
        p = z**3 - z * den**2
        assert np.sum((z * p)**2) <= 14 * den**2 * np.sum(p**2)
        triple = sum(int(a[i] * a[j] * a[k])**2
                     for i in range(n) for j in range(i) for k in range(j))
        linear = np.sum((a * (3 * (a @ a) - 2 * a**2 - den**2))**2)
        assert np.sum(p**2) == len(z) * (36 * triple + linear)
        t = a / den
        error = np.sum((t - np.round(2 * t) / 2)**2)
        cosine = np.mean(np.cos(2 * np.pi * z / den))
        assert 1 - cosine + 1e-12 >= error / 2
        assert 1 - cosine <= 32 * np.pi**2 / 9 * np.mean(p**2) / den**6 + 1e-12


@pytest.mark.parametrize("prime", [5, 13, 17, 37, 41])
def test_border_and_half_entry_patterns(prime):
    c = _basis(prime)
    q = len(c)
    for j in [0, 2, q - 1]:
        x = c[j]
        y = c[(j + 1) % q]
        # One-row and two-row patterns are lattice cases, allowing the two zeros.
        for signal in [2 * x, x + y, x - y]:
            exact = c @ signal
            assert np.all(exact % prime == 0)
            assert np.max(np.abs(exact)) <= 2 * prime
            raw = np.trunc(signal / 2).astype(int)
            assert np.all(np.abs(raw) <= 1)
            assert np.sum((signal - 2 * raw)**2) <= 2


@pytest.mark.parametrize("target", [Q(1, 2), Q(1)])
def test_lattice_mismatch(target):
    for numerator in range(5):
        square = Q(numerator**2, 8)
        assert square < (Q(94, 100) * target)**2 or square > (Q(106, 100) * target)**2


def test_estimate_constants():
    assert 50 * Q(1, 100)**4 < Q(1, 4)
    assert Q(3, 4) - Q(5, 4) * Q(14, 64) > Q(2, 5)
    assert 73**2 * Q(5, 2) <= 14000
    assert 4 * Q(32, 9) * Q(22, 7)**2 * 14000 < 2_000_000
    assert 1415**2 > 2_000_001
    assert 2829**2 > 8_000_000
    assert 2 * Q(103, 3) * 1415 <= 100_000
