"""New local identities in the width, prices and compression notes.

These exercises do not optimize any complete signing or replay a census.
They use exact integers and rationals except where the name says float.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, pi

import pytest


def knot(k):
    assert k % 2 == 1
    return F(comb(k - 1, k // 2), 2 ** (k - 1))


@pytest.mark.parametrize("k", range(1, 14, 2))
def test_majority_and_interpolating_line(k):
    b = knot(k)
    counts = [0] * k
    for v in product((-1, 1), repeat=k):
        for j in range(k):
            counts[j] += v[j] * (1 if sum(v) > 0 else -1)
    assert counts == [b * 2**k] * k
    lo = knot(k + 2)
    slope = 2 * (k + 1) / (k * (k + 2) * b)
    intercept = -F(1, k + 2)
    assert lo == b * k / (k + 1)
    assert slope * lo + intercept == F(1, k + 2)
    assert slope * b + intercept == F(1, k)
    # The numerator of the derivative of cost(r)/r^2 vanishes at lo.
    assert -slope * lo - 2 * intercept == 0


def test_joint_fourth_moment_price():
    # Upper prices 11/7*r^2 and the exact final segment.
    def cost(z):
        if z < F(1, 2):
            return min(F(1, 3), F(11, 7) * z * z)
        return (4 * z - 1) / 3

    cases = set()
    for i in range(161):
        for j in range(i + 1):
            if i**4 + 6 * i**2 * j**2 + j**4 > 160**4:
                continue
            u, v = F(i, 160), F(j, 160)
            cases.add((2 * u >= 1, 2 * v >= 1))
            assert cost(u) + cost(v) <= 1
            if 2 * u >= 1 >= 2 * v:
                assert v**2 <= F(5, 6) * (1 - u)
    assert len(cases) == 3
    # Check the mixed-case polynomial after mapping [2/3,1] to [0,1].
    # P((2+t)/3) = (5 + 83*t + 24*t^2 - 4*t^3)/3.
    for t in map(F, (0, 1, 2, 3)):
        u = (2 + t) / 3
        assert 3 * (-11 - 61 * u + 144 * u**2 - 36 * u**3) == (
            5 + 83 * t + 24 * t**2 - 4 * t**3
        )


def clique(positive, negative, extra, r):
    return (r * (positive + negative))**2 / F(2) - (
        r * (positive**2 + negative**2) / F(2)
    ) + extra * r * (positive - negative)


@pytest.mark.parametrize("m", [6, 8, 10, 12, 16, 64, 32768, 65536])
def test_first_gain_and_exact_margins(m):
    k, r = m - 1, m // 2
    d = F(1, 2 ** (k - 2))
    if k <= 11:
        counts = [0] * k
        for v in product((-1, 1), repeat=k):
            z = -v[0] if all(t == -v[0] for t in v[1:]) else v[0]
            for j in range(k):
                counts[j] += z * v[j]
        assert counts == [(1 - d) * 2**k] + [d * 2**k] * (k - 1)

    packets = [(k - 1, 1, 1, 0), (1, 1 - d, 1, -1), (k - 1, d, 0, 1)]
    needs = [Counter() for _ in range(3)]
    for weight, *values in packets:
        for j, x in enumerate(values):
            if x:
                needs[j][abs(x)] += weight
    assert needs == [Counter({1: k - 1, 1 - d: 1, d: k - 1}),
                     Counter({1: k}), Counter({1: k})]
    value = sum(w * clique(u, v, t, r) for w, u, v, t in packets) / k
    assert value == comb(m, 2) + comb(r, 2) * d**2


@pytest.mark.parametrize("k", [2, 3, 4, 5])
def test_charge_on_nondominant_coefficients(k):
    # Check the bin inequality on first levels obtained by all odd functions.
    half = list(product((-1, 1), repeat=k - 1))
    table = [(1,) + tail for tail in half]
    denom = len(half)
    for outputs in product((-1, 1), repeat=denom):
        b = sorted((abs(sum(s * x for s, x in zip(outputs, col)))
                    for col in zip(*table)), reverse=True)
        delta = denom - b[0]
        deficit = denom**2 - sum(t * t for t in b)
        assert max(b[1:]) <= delta
        assert sum(min(t, denom - t) for t in b) <= k * delta
        assert 2 * denom * sum(min(t, denom - t) for t in b) <= 32767 * deficit


def test_packet_contrast_inequality():
    # Once for each cross pair, with the factor m/4 minimized at m=8.
    for i, j in product(range(-64, 65), repeat=2):
        g = min(abs(i), 64 - abs(i)) + min(abs(j), 64 - abs(j))
        assert 64 * abs(i - j) - 2 * (i - j)**2 <= 64 * g


@pytest.mark.parametrize("m", [8, 16, 32, 64, 128])
def test_majority_gain_float(m):
    k = 2 * round((pi * m * m / 2 - 1) / 2) + 1
    b = knot(k)
    score = (1 - F(1, k)) * comb(m, 2) + clique(b, -b, 1, m // 2)
    assert score - comb(m, 2) == m * b - m * b**2 / 2 - F(comb(m, 2), k)
    assert abs(float(score - comb(m, 2)) - 1 / pi) < 1 / m


def q(a, x):
    return sum(a[i][j] * x[i] * x[j] for i, j in combinations(range(len(x)), 2))


def fields(a, x, s):
    return [s * sum(t * y for t, y in zip(row, x)) for row in a]


@pytest.mark.parametrize("s", [-1, 1])
def test_polarized_gain_and_single_flip(s):
    # One complete board with unequal weights and one with unit signs.
    for scale in (0, 1):
        a = [[0 if i == j else (-1)**(i * j) * (1 + scale * abs(i - j))
              for i in range(5)] for j in range(5)]
        for x, y in product(product((-1, 1), repeat=5), repeat=2):
            u = [(i + j) // 2 for i, j in zip(x, y)]
            v = [(i - j) // 2 for i, j in zip(x, y)]
            fx = [i * h for i, h in zip(x, fields(a, x, s))]
            fy = [j * h for j, h in zip(y, fields(a, y, s))]
            g = [abs(h - k) // 2 for h, k in zip(fx, fy)]
            assert g == [abs(h if i == 0 else k) for i, h, k in zip(
                u, fields(a, u, s), fields(a, v, s))]
            assert 2 * (q(a, u) + q(a, v)) == q(a, x) + q(a, y)
            if scale == 0 and x[:-1] == y[:-1] and x[-1] != y[-1]:
                assert g == [1, 1, 1, 1, abs(fx[-1])]
            covectors = []
            for z in [u, v]:
                c = [0 if i else (1 if h >= 0 else -1) * (j + 1)
                     for j, (i, h) in enumerate(zip(z, fields(a, z, s)))]
                covectors.append([4 * i + t for i, t in zip(z, c)])
                assert s * (q(a, covectors[-1]) - 16 * q(a, z) - q(a, c)) == (
                    4 * sum(g[i] * abs(t) for i, t in enumerate(c))
                )


@pytest.mark.parametrize("xs", [(1, -3, 4, 2), (4, 4, -4, 4), (1, 1, 1, 1, 1)])
def test_overflow_and_group_variance(xs):
    # A single group. Coordinates are scaled by four so r=4 here.
    s = sum(x**2 for x in xs)
    t = s**2 - sum(x**4 for x in xs)
    squares = [sum(x * z for x, z in zip(xs, signs))**2
               for signs in product((-1, 1), repeat=len(xs))]
    assert sum(squares) == len(squares) * s
    assert sum((v - s)**2 for v in squares) == 2 * len(squares) * t
    assert 16 * sum(v for v in squares if v > 64) <= 2 * len(squares) * t


@pytest.mark.parametrize("groups", [1, 2, 3, 4])
def test_common_grouping_preserves_score(groups):
    packets = [(2, -3, 1), (0, 2, -4), (3, -4, 1), (4, 0, -2)]
    a = [[0, -1, 1], [-1, 0, 1], [1, 1, 0]]
    target = sum(q(a, x) for x in packets)
    k = len(packets)
    v = [p[2] for p in packets]
    s = sum(x**2 for x in v)
    t = s**2 - sum(x**4 for x in v)
    variance = 0
    for indices in product(range(groups), repeat=k):
        score = 0
        for signs in product((-1, 1), repeat=k):
            bucket = [[0, 0, 0] for _ in range(groups)]
            for g, e, p in zip(indices, signs, packets):
                for i in range(3):
                    bucket[g][i] += e * p[i]
            score += sum(q(a, x) for x in bucket)
            variance += (sum(x[2]**2 for x in bucket) - s)**2
        # Conditional on any grouping before correcting the entries.
        assert score == 2**k * target
    assert variance * groups == 2 * t * groups**k * 2**k


def test_repack_bins_and_surplus():
    # Squared budgets, using scaled integers. The max item size is 16,
    # the minimum 2/256 of a unit for k=256. Include empty bins and zeros.
    for bins in product((0, 3, 11, 17, 32, 256), repeat=3):
        for amounts in ((2,) * 389, (16, 6, 8, 3) * 27, (5, 9, 16)):
            cursor = 0
            for budget in bins:
                used, count = 0, 0
                while cursor < len(amounts) and used + amounts[cursor] <= budget:
                    used += amounts[cursor]
                    count += 1
                    cursor += 1
                assert used <= budget and count <= 128
                if cursor < len(amounts):
                    assert budget - used < 16
            discarded = sum(amounts[cursor:])
            assert discarded <= max(0, sum(amounts) - sum(bins)) + 16 * len(bins)


@pytest.mark.parametrize("p", [4, 5, 8, 16, 32, 128])
def test_floor_and_clipping_bounds(p):
    for j in range(257):
        x = F(j, 64)
        b = max(min(x, F(3, 2)), 1 - F(1, p))
        assert b <= 1 + (x**p - 1) / p
        assert (b - 1)**2 <= (1 + x**p) / (p * p)
        l = isqrt(p)
        d = F(l, p)
        cut = min(1 + d, x)
        assert (x - cut)**2 <= (1 + d)**(2 - p) * x**p / (p * p)
        assert max(1 - d, cut)**p <= x**p + (1 - d)**p
        assert abs(max(1 - d, cut) - 1) <= d


def test_conditional_covariance_with_different_sign_means():
    # A single vertex. Each atom is (sign, amplitude correction, local field).
    atoms = [(1, F(2, 9), 3), (1, F(1, 4), 1), (1, F(-1, 3), -1),
             (-1, F(-1, 4), 6), (-1, F(0), 8)]
    lhs = rhs = 0
    for s, e, f in atoms:
        pool = [(u, v) for t, u, v in atoms if t == s]
        lhs += (e - sum(u for u, v in pool) / len(pool)) * f
        rhs += sum((e - u) * (f - v) for u, v in pool) / (2 * len(pool))
    assert lhs == rhs != 0
