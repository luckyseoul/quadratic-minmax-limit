"""Exact arithmetic and small identities supporting the masked-field draft."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path

import pytest

from scripts import masked_fields as mf


@pytest.mark.parametrize("row", mf.ROWS)
def test_claimed_bound(row):
    p, v, z, b, bound = row
    note = (Path(__file__).resolve().parents[1] / "evidence" /
            "NOTE_2026-12-16_MASKED_FIELDS.md").read_text()
    assert f"| {p} | {v} | {z} | {b} | {bound} |" in note
    assert mf.lower(row) > Q(bound)


@pytest.mark.parametrize("x,d", [(0, 1), (1, 3), (71, 100),
                                  (10**40-1, 10**40)])
def test_directed_rounding(x, d):
    n = mf.b_floor(x, d)
    target = Q(d*d, d*d-x*x)
    assert Q(n, mf.SCALE)**2 <= target < Q(n+1, mf.SCALE)**2
    assert mf.root_floor(target) == Q(n, mf.SCALE)


def test_rejects_inadmissible_z():
    with pytest.raises(ArithmeticError, match="initial slope"):
        mf.lower(("0.75", "0.71", "0.709", "0", "0"), n=16)


@pytest.mark.parametrize("t,m,n", [(1, 3, 4), (2, 3, 7), (3, 5, 8), (4, 4, 9)])
def test_conditioning_and_two_stage_sample(t, m, n):
    p = Q(t, m)
    masses = [comb(m, j)*p**j*(1-p)**(m-j) for j in range(m+1)]
    assert masses[t] == max(masses) >= Q(1, m+1)
    assert Q(comb(n-t, m-t), comb(n, m)*comb(m, t)) == Q(1, comb(n, t))


def test_triangle_loss_and_prescribed_side_assembly():
    # Fix the signs incident to vertex zero by switching, then enumerate.
    vertices = tuple(range(5))
    edges = list(combinations(vertices[1:], 2))
    for signs in product((-1, 1), repeat=len(edges)):
        a = [[int(i != j) for j in vertices] for i in vertices]
        for (i, j), sign in zip(edges, signs):
            a[i][j] = a[j][i] = sign

        def trace3(side):
            return sum(a[i][j]*a[j][k]*a[k][i]
                       for i, j, k in product(side, repeat=3))

        def scores(side):
            values = [sum(a[i][j]*x[i]*x[j] for i, j in combinations(side, 2))
                      for spins in product((-1, 1), repeat=len(side))
                      for x in [dict(zip(side, spins))]]
            return max(values), -min(values)

        full = max(scores(vertices))
        for i in vertices:
            shorter = tuple(j for j in vertices if i != j)
            cube_ii = sum(a[i][j]*a[j][k]*a[k][i]
                          for j, k in product(vertices, repeat=2))
            assert trace3(vertices) - trace3(shorter) == 3*cube_ii
            assert abs(cube_ii) <= 2*full
        for side in combinations(vertices, 3):
            other = tuple(j for j in vertices if j not in side)
            assert full >= max(scores(other)) + min(scores(side))
