"""Exact examples checking the algebra in NOTE_2026-12-15_FLIP_TRANSFER.

Use finite maxima and rational weights throughout. No simulation, and
no inference from the small orders to asymptotic or optimal constants.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, prod

import pytest


def signs(m):
    return product((-1, 1), repeat=m)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


@cache
def edges(n):
    return tuple(combinations(range(n), 2))


@cache
def group(n):
    return tuple(
        tuple(s * x[i] * x[j] for i, j in edges(n))
        for x in signs(n) if x[0] == 1
        for s in (-1, 1)
    )


def change(x, i, delta):
    return x[:i] + (x[i] + delta,) + x[i + 1:]


def multiply(x, y):
    return tuple(a * b for a, b in zip(x, y, strict=True))


def score(n, x):
    return max(dot(x, y) for y in group(n))


def data(n, x):
    vals = {y: dot(x, y) for y in group(n)}
    best = max(vals.values())
    winners = [y for y, v in vals.items() if v == best]
    gaps = tuple(
        best - max(v for y, v in vals.items() if y[i] != winners[0][i])
        for i in range(len(x))
    )
    return vals, best, winners, gaps


def noise_weights(k, mode):
    if mode == "zero":
        return (0,) * k
    if mode == "cancel":
        return tuple(1 if i % 2 else -1 for i in range(k))
    if mode == "even":
        return tuple(2 * (i % 4 - 2) for i in range(k))
    return tuple(F(i % 7 - 3, 2) for i in range(k))


@pytest.mark.parametrize("n", [3, 4, 5, 6])
@pytest.mark.parametrize("mode", ["zero", "cancel", "even", "fractional"])
def test_changes_subgroup_and_exact_remainder(n, mode):
    k = len(edges(n))
    t = noise_weights(k, mode)
    tests = [
        (1,) * k,
        tuple((-1) ** i for i in range(k)),
        tuple(1 if (i - j) % n in (1, n - 1) else -1 for i, j in edges(n)),
    ]
    for b in tests:
        x = tuple(b[i] + t[i] for i in range(k))
        vals, best, winners, gaps = data(n, x)
        a = [max(F(4 - g, 2), 0) for g in gaps]
        delta = [score(n, change(x, i, -2 * b[i])) - best for i in range(k)]
        for i in range(k):
            sym = sum(score(n, change(x, i, step)) for step in (-2, 2))
            assert sym - 2 * best == 2 * a[i]
        for w in winners:
            for v in set(gaps) | {0, 2, 4}:
                sub = {(1,) * k}
                for y, val in vals.items():
                    if best - val <= v:
                        z = multiply(y, w)
                        sub |= {multiply(z, u) for u in sub}
                assert sub <= vals.keys()
                mask = tuple(sum(u[i] for u in sub) for i in range(k))
                assert mask == tuple(len(sub) * (g > v) for g in gaps)
                assert sum(x[i] * w[i] for i in range(k) if gaps[i] <= v) >= 0
            for i in range(k):
                c = b[i] * w[i]
                assert delta[i] == -2 * c + (1 + c) * a[i]
                free = {
                    s: max(val - s * x[i] for y, val in vals.items() if y[i] == s)
                    for s in (-1, 1)
                }
                h = x[i] + F(free[1] - free[-1], 2)
                assert w[i] * (2 - a[i]) == max(-2, min(h, 2))
            correction = sum(t[i] * w[i] * (2 - a[i]) for i in range(k))
            slack = sum(x[i] * w[i] * a[i] for i in range(k))
            assert sum(delta) + 2 * best - correction - sum(a) == slack >= 0


@pytest.mark.parametrize("n", [3, 4, 5, 6])
def test_centered_clip_conditionally(n):
    k = len(edges(n))
    b = tuple((-1) ** (i // 3) for i in range(k))
    fixed = noise_weights(k, "fractional")
    for i in range(k):
        expectation = 0
        for t, prob in ((-3, F(2, 5)), (2, F(3, 5))):
            x = tuple(b[j] + (t if j == i else fixed[j]) for j in range(k))
            _, _, winners, gaps = data(n, x)
            expectation += prob * t * winners[0][i] * min(2, F(gaps[i], 2))
        assert expectation >= 0


@cache
def radial(n, b):
    _, best, winners, gaps = data(n, b)
    counts = {
        sum(2 * (g == 0) + (g == 2)
            for i, g in enumerate(gaps) if b[i] == w[i])
        for w in winners
    }
    assert len(counts) == 1
    return best, counts.pop(), gaps, winners


@pytest.mark.parametrize("n", [3, 4, 5])
def test_edge_local_minima_and_identity(n):
    local = 0
    k = len(edges(n))
    for b in signs(k):
        best, count, gaps, winners = radial(n, b)
        after = [radial(n, change(b, i, -2 * b[i]))[0] for i in range(k)]
        assert sum(after) - k * best + 2 * best == 2 * count
        assert 2 * count >= 2 * gaps.count(0) + gaps.count(2)
        for w in winners:
            flexible = [i for i, g in enumerate(gaps) if g <= 2]
            assert 2 * sum(w[i] == b[i] for i in flexible) >= len(flexible)
        if n % 4 == 1:
            assert all(g % 4 == 0 for g in gaps)
        if best <= min(after):
            local += 1
            assert sum(g > 2 for g in gaps) <= best
            if n % 4 == 1:
                assert set(after) == {best + 2}
                assert gaps.count(0) >= k - best
    assert local > 0


@pytest.mark.parametrize("n", [3, 4, 5])
@pytest.mark.parametrize("rho", [F(0), F(1, 9), F(5, 8), F(1)])
def test_scaled_derivative_from_product_polynomial(n, rho):
    """Compute P - rho*dP/drho directly, even at polynomial endpoints."""
    k = len(edges(n))
    a = tuple((-1) ** (i % 3) for i in range(k))
    layers = Counter()
    for b in signs(k):
        d = sum(u != v for u, v in zip(a, b, strict=True))
        best, count, _, _ = radial(n, b)
        layers[d, "score"] += best
        layers[d, "response"] += count
        layers[d, "mass"] += 1
    total = p = dp = expectation = 0
    for d in range(k + 1):
        ls = [-1] * d + [1] * (k - d)
        terms = [(1 + rho * s) / 2 for s in ls]
        mass = prod(terms)
        derivative = sum(
            F(s, 2) * prod(terms[:j] + terms[j + 1:]) for j, s in enumerate(ls)
        )
        total += mass * layers[d, "mass"]
        p += mass * layers[d, "score"]
        dp += derivative * layers[d, "score"]
        expectation += mass * layers[d, "response"]
    assert total == 1
    assert p - rho * dp == expectation >= 0


@pytest.mark.parametrize("n", [4, 5, 8, 9, 16, 23])
def test_signed_center_disagreement_and_local_comparison(n):
    def feature(s, x, i, j):
        return 1 if i == j else s * x[i] * x[j]

    x = tuple((-1) ** j for j in range(n))
    for h in range(n + 1):
        y = tuple(-u if j < h else u for j, u in enumerate(x))
        for s in (-1, 1):
            changes = [
                sum(feature(1, x, i, j) != feature(s, y, i, j) for j in range(n))
                for i in range(n)
            ]
            if s == -1:
                assert sum(changes) == n * n - n - 2 * h * (n - h)
                assert 4 * sum(changes) >= n * n
            else:
                assert sum(changes) == 2 * h * (n - h)
                if min(h, n - h) * 8 >= n:
                    assert 32 * sum(changes) >= 7 * n * n
                if 4 * h <= n:
                    assert all(4 * changes[i] >= 3 * n for i in range(h))


@pytest.mark.parametrize("n", [3, 4, 5])
def test_joint_flip_kernel_with_loops(n):
    # Match series coefficients for a fixed number of ordered pair trials.
    pairs = [None if i == j else edges(n).index(tuple(sorted((i, j))))
             for i in range(n) for j in range(n)]
    for length in range(4):
        parity = Counter()
        for trial in product(pairs, repeat=length):
            mask = 0
            for e in trial:
                if e is not None:
                    mask ^= 1 << e
            parity[mask] += 1
        for size in range(len(edges(n)) + 1):
            sub = (1 << size) - 1
            observed = sum(cnt * (-1) ** (mask & sub).bit_count()
                           for mask, cnt in parity.items())
            assert observed == (n * n - 4 * size) ** length


@pytest.mark.parametrize("n", [3, 4, 5])
def test_single_extension_and_column_matching(n):
    b = tuple((-1) ** (i // 2) for i in range(comb(n, 2)))
    for row in signs(n):
        actual = tuple(row[i] if j == n else b[edges(n).index((i, j))]
                       for i, j in edges(n + 1))
        pred = max(dot(b, y) + dot(row, x) for x in signs(n)
                   for y in [tuple(s * x[i] * x[j] for i, j in edges(n))
                             for s in (-1, 1)])
        assert score(n + 1, actual) == pred
    # Shatter the first two coordinates. Pick one old representative
    # for each pattern, then prescribe only the two column sums.
    reps = {u: u + (1,) * (n - 2) for u in signs(2)}
    old = {u: dot(b, tuple(x[i] * x[j] for i, j in edges(n)))
           for u, x in reps.items()}
    gain = 0
    for a in signs(2 * n):
        cols = tuple(x + z for x, z in zip(a[:n], a[n:], strict=True))
        u = tuple(1 if x >= 0 else -1 for x in cols[:2])
        s = 1 if old[u] >= 0 else -1
        for z in (-1, 1):
            gain += s * (old[u] + s * dot(reps[u], cols) + z) - abs(old[u])
    assert gain == 2 * 2 ** (2 * n + 1)  # E|walk of length two| = 1
