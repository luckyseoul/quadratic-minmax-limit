"""Finite checks of the Gaussian path reduction, with explicit finite laws."""

import itertools
import math

import numpy as np
import pytest


def prefix(x, size):
    return x.reshape(size, -1, x.shape[-1]).mean(axis=1)


def conditional_budgets(x, sizes):
    f = x - x.mean(axis=1, keepdims=True)
    return np.array([np.mean(prefix(f, size) ** 2) for size in sizes])


def independent_suffix_cost(m, size):
    y = m.reshape(size, -1)
    return np.abs(y[:, :, None] - y[:, None, :]).mean() + np.mean(y.mean(axis=1) ** 2)


@pytest.mark.parametrize("k", [1, 2, 3, 5])
def test_boolean_quantile_and_prefix_prices(k):
    rng = np.random.default_rng(9 + k)
    s = 30
    x = rng.choice([-1.0, 1.0], size=(2**k, s))
    x[2 ** (k - 1) :] = -x[: 2 ** (k - 1)][::-1, ::-1]
    sizes = 2 ** np.arange(k + 1)
    t = conditional_budgets(x, sizes)
    opt = conditional_budgets(np.sort(x, axis=1), sizes)
    expected = np.array([1 - independent_suffix_cost(x.mean(axis=1), size) for size in sizes])
    assert np.allclose(opt, expected)
    assert np.all(t <= opt + 1e-13)
    assert np.all(np.diff(opt) >= -1e-13)
    assert opt[-1] == pytest.approx(t[-1])


@pytest.mark.parametrize("k", [2, 3, 5])
def test_mixture_concavity(k):
    rng = np.random.default_rng(377 * k)
    sizes = 2 ** np.arange(k + 1)
    x, y = rng.normal(size=(2, 2**k, 30))
    mixed = np.column_stack([x, x, y])

    def opt(z):
        return conditional_budgets(np.sort(z, axis=1), sizes)

    assert np.all(opt(mixed) >= (2 * opt(x) + opt(y)) / 3 - 1e-13)


@pytest.mark.parametrize("k", [1, 2, 3, 4])
def test_seed_absorbs_conditional_subbins_and_lag(k):
    rng = np.random.default_rng(3451 + k)
    labels = np.array(list(itertools.product(range(4), repeat=k)))
    x = rng.uniform(-1, 1, size=(4**k, 8))
    x[4**k // 2 :] = -x[: 4**k // 2][::-1, ::-1]
    full = conditional_budgets(x, 4 ** np.arange(k + 1))
    bins = (labels // 2) @ (2 ** np.arange(k)[::-1])
    seed = (labels % 2) @ (2 ** np.arange(k)[::-1])
    order = np.argsort(bins * 2**k + seed)
    y = x[order].reshape(2**k, -1)
    binned = conditional_budgets(y, 2 ** np.arange(k + 1))
    assert np.all(binned >= full - 1e-13)
    # A mixture of k copies of y and a fresh fair-sign branch.
    signs = np.tile([-1.0, 1.0], (len(y), y.shape[1] // 2))
    mixture = np.column_stack([y] * k + [signs])
    delayed = conditional_budgets(mixture, 2 ** np.arange(k))
    assert np.all(delayed >= (k * binned[:-1] + 1) / (k + 1) - 1e-13)
    c2 = min(1.0, min(full[1:] * k / np.arange(1, k + 1)))
    assert np.all(delayed >= c2 * np.arange(1, k + 1) / (k + 1) - 1e-13)


@pytest.mark.parametrize("k", [1, 2, 3, 5])
def test_rademacher_grid_constructs_predictors(k):
    # Product of the positive and negative normal halves.
    labels = np.array(list(itertools.product([-1, 1], repeat=k)))
    g = math.sqrt(2 / math.pi / k) * labels.sum(axis=1)
    m = np.clip(np.round(8 * g), -15, 15).astype(int) / 16
    u = (np.arange(32) + 0.5) / 16 - 1
    x = np.where(u <= m[:, None], 1, -1)
    assert np.allclose(x.mean(axis=1), m)
    f = x - m[:, None]
    t = conditional_budgets(x, 2 ** np.arange(k))
    a = 0.99 * math.sqrt(min(t / np.arange(1, k + 1)))
    tests = []
    for j in range(k):
        proj = np.repeat(prefix(f, 2**j), 2 ** (k - j), axis=0)
        noise = np.tile(u ** (2 * j + 1), (len(x), 1))
        for old in tests:
            proj -= np.mean(proj * old) * old
            noise -= np.mean(noise * old) * old
        pp = np.mean(proj**2)
        assert pp >= a**2 - 1e-13
        noise -= np.mean(noise * proj) / pp * proj
        new = (a / pp) * proj + math.sqrt((1 - a * a / pp) / np.mean(noise**2)) * noise
        assert np.allclose(new[::-1, ::-1], -new)
        assert np.allclose(new.mean(axis=1), 0)
        assert np.mean(new * x) == pytest.approx(a)
        tests.append(new)
    flat = np.array(tests).reshape(k, -1)
    assert np.allclose(flat @ flat.T / x.size, np.eye(k))
    b = m @ labels * math.sqrt(2 / math.pi) / len(m)
    assert a * b.sum() == pytest.approx(math.sqrt(k) * a * np.mean(m * g))


def test_early_variance_shift_on_discrete_symmetric_law():
    y = np.array([-3.0, -1.0, 1.0, 3.0])[:, None]
    z = np.array([-0.5, 0.5])[None, :]
    h = np.where(abs(y) < 2, 1.0, -1.0)
    assert h.mean() == 0

    def cost(e):
        r = (y + z)[:, :, None] + np.sqrt(1 + e * h)[:, :, None] * [-1, 1]
        x = (r**2) / 2
        return np.mean(x * np.log(x)), x.mean()

    baseline, v = cost(0)
    perturbed, new_v = cost(0.02)
    assert v == pytest.approx(new_v)
    assert perturbed < baseline
