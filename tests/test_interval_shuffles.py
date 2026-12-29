"""Finite checks for the interval construction. No asymptotic claim is tested."""

from fractions import Fraction
from itertools import product

import numpy as np
import pytest


def _split(rows, count, rng):
    """Unnormalized split on row vectors, retaining exact integer coefficients."""
    if count == 1:
        return [rows]
    rows = rows[rng.permutation(len(rows))] * rng.choice([-1, 1], (len(rows), 1))
    left, right = np.split(rows, 2)
    return (_split(left + right, count // 2, rng)
            + _split(left - right, count // 2, rng))


def _conference6():
    c = np.ones((6, 6), dtype=np.int64)
    np.fill_diagonal(c, 0)
    for i in range(5):
        for j in range(5):
            if (i - j) % 5 in (2, 3):
                c[i, j] = -1
    np.testing.assert_array_equal(c @ c.T, 5 * np.eye(6))
    return c


@pytest.mark.parametrize(("streams", "span"), [(2, 2), (4, 2), (2, 4), (8, 2), (16, 8)])
def test_each_oriented_pair_has_one_route(streams, span):
    k = streams * span
    g = 2 * k + 1
    counts = np.zeros((g, g), dtype=int)
    for start in range(g):
        senders = [(start - 1 - j * span) % g for j in range(streams)]
        destinations = [(start + b) % g for b in range(span)]
        assert len(set(senders + destinations)) == streams + span
        counts[np.ix_(senders, destinations)] += 1
    np.testing.assert_array_equal(counts + counts.T, 1 - np.eye(g))
    np.testing.assert_array_equal(counts.sum(axis=1), np.full(g, k))
    np.testing.assert_array_equal(counts.sum(axis=0), np.full(g, k))


@pytest.mark.parametrize("seed", [3, 11, 65])
def test_exact_shuffles_fill_and_score(seed):
    # Small dimensions suffice for the algebra before taking the limits.
    rng = np.random.default_rng(seed)
    streams, span, leaves = 2, 2, 4
    k, length = streams * span, leaves * 6
    g = 2 * k + 1
    size = g * length
    roots = np.split(np.eye(size, dtype=np.int64), g)
    sent = [_split(root, streams, rng) for root in roots]
    pool = [
        np.vstack([sent[(v - 1 - j * span) % g][j] for j in range(streams)])
        for v in range(g)
    ]
    routed = [_split(group, span, rng) for group in pool]
    incoming = [
        np.vstack([routed[(u - j) % g][j] for j in range(span)])
        for u in range(g)
    ]
    conf = _conference6()
    out = []
    for u, data in enumerate(incoming):
        cover = np.abs(data).sum(axis=0).reshape(g, length)
        assert np.all(cover == np.array([1 <= (u-i) % g <= k for i in range(g)])[:, None])
        for block in _split(data, leaves, rng):
            block = block[rng.permutation(6)] * rng.choice([-1, 1], (6, 1))
            out.append(conf @ block)
    r = np.vstack(out)
    np.testing.assert_array_equal(r.T @ r, k * (length - leaves) * np.eye(size))
    rows = np.arange(size) // length
    offset = (rows[:, None] - rows[None, :]) % g
    eligible = (1 <= offset) & (offset <= k)
    assert not np.any(r[~eligible])
    assert np.max(np.abs(r)) == 1
    holes = eligible & (r == 0)
    assert np.all(holes.sum(axis=0) == k * leaves)
    assert np.all(holes.sum(axis=1) == k * leaves)
    cross = r + holes
    upper = np.triu(rng.choice([-1, 1], (size, size)) * (offset == 0), 1)
    internal = upper + upper.T
    directed = np.kron(cross.T, [[1, -1], [1, -1]])
    signed = directed + directed.T + np.kron(internal, np.ones((2, 2), dtype=int))
    signed += np.kron(np.eye(size, dtype=int), [[0, 1], [1, 0]])
    np.testing.assert_array_equal(np.abs(signed), 1 - np.eye(2 * size))
    np.testing.assert_array_equal(signed.T, signed)
    for x in rng.integers(-4, 5, (8, 2 * size)):
        a2 = x[::2] + x[1::2]
        b2 = x[::2] - x[1::2]
        assert x @ signed @ x == (
            2 * b2 @ cross @ a2 + a2 @ internal @ a2 + 2 * (x[::2] @ x[1::2])
        )


@pytest.mark.parametrize("seed", [17, 8, 58])
def test_overloaded_pools_use_orthogonal_budgets(seed):
    rng = np.random.default_rng(seed)
    streams, span, length = 16, 2, 64
    g = 2 * streams * span + 1
    sender = np.zeros((g, length))
    for u in range(g):
        j = rng.integers(streams)
        if u in [(-1 - i * span) % g for i in range(streams)]:
            j = next(i for i in range(streams) if u == (-1 - i * span) % g)
        sender[u, j * (length // streams):(j + 1) * (length // streams)] = np.sqrt(streams)
    pool = np.array([
        np.concatenate([np.split(sender[(v - 1 - j * span) % g], streams)[j]
                        for j in range(streams)]) for v in range(g)
    ])
    energy = np.sum(pool**2, axis=1)
    maps = [np.linalg.qr(rng.normal(size=(length, length)))[0] for _ in range(g)]
    target = rng.choice([-1, 0, 1], size=pool.shape)
    pieces = np.array([np.split(maps[v] @ pool[v], span) for v in range(g)])
    arrival = np.vstack([np.concatenate([pieces[(u - j) % g, j] for j in range(span)])
                         for u in range(g)])
    assert energy.max() > 4 * span * length
    assert energy[energy > 4 * span * length].sum() <= 4 * np.sum((arrival - target)**2)


@pytest.mark.parametrize("s", [2.0, 11.0, 25.0])
def test_noisy_coupling_identity(s):
    # The two output noisy signs become independent of each other conditional
    # on the absolute values, by the two symmetries of the input pair.
    rng = np.random.default_rng(711)
    x, y = rng.choice([0.0, 0.5, 1.0], (2, 31))
    x += rng.normal(size=len(x)) / np.sqrt(s)
    y += rng.normal(size=len(y)) / np.sqrt(s)
    pairs = np.array([(x, y), (y, x), (-x, -y), (-y, -x)])
    u = (pairs[:, 0] + pairs[:, 1]) / np.sqrt(2)
    v = (pairs[:, 0] - pairs[:, 1]) / np.sqrt(2)
    np.testing.assert_allclose((u + v) / np.sqrt(2), pairs[:, 0], atol=1e-15)
    for i in range(len(x)):
        assert set(zip(np.sign(u[:, i]), np.sign(v[:, i]))) == set(product([-1, 1], repeat=2))
    np.testing.assert_allclose(np.abs(u), np.tile(np.abs(u[0]), (4, 1)))
    np.testing.assert_allclose(np.abs(v), np.tile(np.abs(v[0]), (4, 1)))


@pytest.mark.parametrize("w", [1, 2, 3, 4])
def test_grid_and_vertex_price(w):
    inputs = np.array(list(product([-1, 1], repeat=w)), dtype=int)
    half = inputs[inputs[:, 0] == 1]
    for choice in product([-1, 1], repeat=len(half)):
        coeff = np.abs(np.array(choice) @ half)
        # Coefficients have denominator len(half).
        square = coeff @ coeff
        error = np.minimum(coeff, len(half) - coeff)
        assert 100 * square + 3 * (error @ error) <= 100 * len(half)**2
        assert np.all(((2**w) * coeff) % len(half) == 0)


@pytest.mark.parametrize("h", [1, 2, 3, 4, 9, 80, 500])
def test_normalization_and_error_budgets(h):
    k = 2 ** (4 * h)
    assert 2 * Fraction(1, 400) <= 1
    assert Fraction(25, 1000) + Fraction(1, 128 * k) <= Fraction(3, 100)
    assert Fraction(2, 256 * k) + Fraction(1, 128 * k) == Fraction(1, 64 * k)
    assert ((1 + Fraction(1, 64 * k))**2
            < (1 - Fraction(1, 8 * k))**2 * (1 + Fraction(1, 2 * k)))


@pytest.mark.parametrize("y", [2, 3, 5, 30, 70, 1000, 10**9])
def test_five_symbol_gaussian_envelope(y):
    b = 50
    assert 1 + Fraction(24 * y, y + b) <= Fraction(25 * y, y + 24)
