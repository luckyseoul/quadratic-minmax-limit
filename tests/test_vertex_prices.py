"""Finite checks for the vertex price comparison. No all-orders claim."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
MINIMA = {0: 0, 1: 0, **{
    int(k): v["m"] for k, v in json.loads(
        (ROOT / "evidence/exact_m_table.json").read_text()
    ).items() if k.isdigit() and int(k) <= 15
}}


def spins(n):
    return product((-1, 1), repeat=n)


def q(a, x):
    return sum(a[i][j] * x[i] * x[j] for i, j in combinations(range(len(x)), 2))


def principal(a, indices):
    return tuple(tuple(a[i][j] for j in indices) for i in indices)


def norm(a):
    return max(abs(q(a, x)) for x in spins(len(a)))


def signing(n, signs):
    a = [[0] * n for _ in range(n)]
    for (i, j), sign in zip(combinations(range(n), 2), signs, strict=True):
        a[i][j] = a[j][i] = sign
    return tuple(tuple(row) for row in a)


def cost(b, rows, x):
    return abs(q(b, x)) + sum(abs(sum(u * v for u, v in zip(row, x, strict=True)))
                              for row in rows)


def v(b, rows):
    return max(cost(b, rows, x) for x in spins(len(b)))


def price_interval(n, table):
    left = max(F(table[n] - table[j], n - j) for j in table if j < n)
    right = min(F(table[j] - table[n], j - n) for j in table if j > n)
    return left, right


def test_truncated_prices_and_ties():
    # The upper endpoint depends on the final truncation. No assertion
    # about winners in the infinite problem uses this table.
    intervals = {i: price_interval(i, MINIMA) for i in range(2, 15)}
    assert [i for i, (p, q_) in intervals.items() if p < q_] == [6, 14]
    assert intervals[10] == (2, 2)
    prizes = {i: 2 * i - m for i, m in MINIMA.items()}
    assert {i for i in prizes if prizes[i] == max(prizes.values())} == {6, 10, 14}


@pytest.mark.parametrize("n", [6, 14])
def test_strict_support_over_table(n):
    price = F(3 * MINIMA[n], 2 * n)
    # (4) with gamma=1/10 over the finite table only.
    for k, value in MINIMA.items():
        gap = value - MINIMA[n] - price * (k - n)
        assert gap >= 0
        assert 100 * (k + n) * gap**2 >= (k - n)**4


def test_continuous_support_lower_estimate():
    # With u=sqrt(r), r^(3/2)-1-3(r-1)/2 = (u-1)^2(u+1/2).
    # Test the coefficient after cancelling (u-1)^2, including u=1.
    for j in range(601):
        u = F(j, 120)
        assert (u + F(1, 2))**2 * (1 + u**2) >= F(9, 64) * (u + 1)**4


def test_fractional_row_gap():
    b = signing(2, (1,))
    assert {v(b, [row]) for row in spins(2)} == {3}
    assert {F(cost(b, [(1, 1)], x) + cost(b, [(1, -1)], x), 2)
            for x in spins(2)} == {2}


@pytest.mark.parametrize("s", range(4))
def test_signing_the_missing_edges(s):
    # Exhaust all two-vertex cores, row multisets up to row sign, and
    # internal fillings. These are different from order-minimum scans.
    for e in (-1, 1):
        b = signing(2, (e,))
        for rows in combinations_with_replacement(((1, -1), (1, 1)), s):
            value = v(b, rows)
            for x in spins(2):
                fields = [sum(r * z for r, z in zip(row, x, strict=True)) for row in rows]
                assert max(abs(q(b, x) + sum(f * z for f, z in zip(fields, y, strict=True)))
                           for y in spins(s)) == cost(b, rows, x)
            for edges in spins(s * (s - 1) // 2):
                d = signing(s, edges)
                a = tuple(b[i] + tuple(row[i] for row in rows) for i in range(2))
                a += tuple(row + d[i] for i, row in enumerate(rows))
                assert abs(norm(a) - value) <= norm(d)


def cycle():
    return tuple(tuple(0 if i == j else 1 if (i - j) % 5 in (1, 4) else -1
                       for j in range(5)) for i in range(5))


def six():
    return tuple(row + (1,) for row in cycle()) + ((1,) * 5 + (0,),)


@pytest.mark.parametrize("t", range(1, 6))
def test_replacements_on_six(t):
    a = six()
    assert norm(a) == MINIMA[6]
    p = F(3 * norm(a), 12)
    # Contact over the finite table suffices for the s used here.
    for deleted in combinations(range(6), t):
        kept = tuple(i for i in range(6) if i not in deleted)
        b = principal(a, kept)
        r = tuple(tuple(a[i][j] for j in kept) for i in deleted)
        c = principal(a, deleted)
        old = v(b, r)
        assert abs(old - MINIMA[6]) <= norm(c)
        choices = tuple((1,) + row for row in spins(len(b) - 1))
        for s in range(min(2*t, 3) + 1):
            for u in combinations_with_replacement(choices, s):
                # Independently eliminate the old spin deficits in (8).
                z = max(cost(b, u, x) - cost(b, r, x) - (old - cost(b, r, x))
                        for x in spins(len(b))) - p * (s - t)
                gap = z + old - MINIMA[6] + MINIMA[s]
                assert gap >= 0
                assert 100 * (12 + s - t) * gap**2 >= (s - t)**4


def test_hidden_and_visible_on_cycle():
    a = cycle()
    assert norm(a) == 4
    for t in range(1, 5):
        blocks = list(combinations(range(5), 5 - t))
        survive = F((5 - t) * (4 - t), 20)
        for x in spins(5):
            hidden = F(sum(q(principal(a, b), tuple(x[i] for i in b))
                           for b in blocks), len(blocks))
            assert hidden == survive * q(a, x)
        if t == 1:
            assert {norm(principal(a, b)) for b in blocks} == {4}


def test_visible_cost_at_fifteen():
    data = json.loads((ROOT / "evidence/K15_exact_minimizer_20260911.json").read_text())
    a = data["A"]
    assert len(a) == 15 and all(len(row) == 15 for row in a)
    assert all(a[i][i] == 0 for i in range(15))
    assert all(a[i][j] == a[j][i] in (-1, 1) for i, j in combinations(range(15), 2))
    scores = [norm(principal(a, b)) for b in combinations(range(15), 14)]
    top = norm(a)
    assert top == 27 and min(scores) == 21
    assert F(sum(scores), 15) == F(131, 5)
    hidden = top * F(14 * 13, 15 * 14)
    assert hidden == F(117, 5)
    assert (top - min(scores)) / (top - hidden) == F(5, 3)
