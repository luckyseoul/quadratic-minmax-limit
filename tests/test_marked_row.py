"""Independent checks on the two-rate integer table with only NumPy."""
from functools import cache
import hashlib
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"evidence"/"marked_row_20261216"
OLD = ROOT/"evidence"/"deletion_game_20261215"/"exact"


@cache
def table():
    with np.load(DATA/"counts.npz") as f:
        return dict(f)


def test_integrity():
    for line in (DATA/"SHA256SUMS").read_text().splitlines():
        h, path = line.split()
        assert hashlib.sha256((DATA/path).read_bytes()).hexdigest() == h


@pytest.mark.parametrize("k", range(37))
def test_distinct_counts(k):
    d = table()
    assert d["mult"].tolist() == [5, 5]
    for j in range(10):
        for z in d["hist"][:, k, j]:
            assert z.min() >= 0 and int(z.sum()) == comb(36, k)*comb(9, j)


def independent(i, k, j):
    # Work on labelled signs, without switching, graph software or class ids.
    a = json.loads((OLD/"distance.json").read_text())["full"]
    u = [v for v in range(10) if v != i]
    x = np.asarray(list(product((-1, 1), repeat=8)), np.int16)
    x = np.column_stack([x, np.ones(len(x), np.int16)])
    edges = list(combinations(range(9), 2))

    def sign(r, s):
        return 1-2*((a[r] >> s) & 1)

    row = np.array([sign(i, v) for v in u], np.int16)
    inside = np.array([sign(u[r], u[s]) for r, s in edges], np.int16)
    bases = np.column_stack([x[:, r]*x[:, s] for r, s in edges])
    noisy = np.broadcast_to(inside, (comb(36, k), 36)).copy()
    for b, chosen in enumerate(combinations(range(36), k)):
        noisy[b, list(chosen)] *= -1
    scores = noisy @ bases.T
    counts = np.zeros(len(table()["labels"]), dtype=np.int64)
    indices = {tuple(h): t for t, h in enumerate(table()["labels"])}
    for chosen in combinations(range(9), j):
        w = row.copy()
        w[list(chosen)] *= -1
        field = np.abs(x @ w)
        parts = []
        for y in (scores, -scores):
            p = y.max(axis=1)
            e = (field[None, :]*(y == p[:, None])).max(axis=1)
            # At a tie prefer the largest old score.
            arg = np.argmax(100*(y+field[None, :])+y, axis=1)
            parts.extend([p, e, y[np.arange(len(y)), arg], field[arg]])
        for item in zip(*parts):
            counts[indices[item]] += 1
    return counts


@pytest.mark.parametrize("i", range(10))
def test_all_deletions_and_large_row_changes(i):
    z = table()["hist"]
    candidates = {0, 1}
    for k, j in [(0, 0), (0, 4), (1, 2), (2, 1), (3, 0), (36, 9)]:
        obs = independent(i, k, j)
        candidates = {r for r in candidates if np.array_equal(z[r, k, j], obs)}
        assert candidates
    assert len(candidates) == 1


@pytest.mark.parametrize("modified,den", product((False, True), (64, 16)))
def test_both_margins_and_direction(modified, den):
    minima = json.loads((DATA/"minima.json").read_text())
    for r in minima["minima"]:
        if (r["modified"], r["den"]) == (modified, den):
            assert r["outside_gap_lower_units"] > 0
            if r["n"] == 10:
                assert r["indices"] == [25983]
            else:
                assert r["indices"] == ([1582, 2009] if modified else [1975])

    game = next(r for r in json.loads((DATA/"payoff.json").read_text())["games"]
                if (r["modified"], r["den"]) == (modified, den))
    grid = game["values"]
    assert len(grid) == 9 and grid[0]["endpoint_minus_initial"] == 0
    assert (grid[0]["credited_margin"] > 1) == (den == 16)
    assert grid[0]["field_margin"] < -1 and grid[-1]["credited_margin"] < -1
    for r in grid:
        assert abs(r["gain"]-r["keep"]-r["change_sign"]-r["change_spin"]) <= 4
        assert abs(r["credited_margin"]-r["field_margin"]-r["surplus"]) <= 3
    bounds = json.loads((DATA/"derivative.json").read_text())["records"][str(den)]
    assert bounds["subdivision"] == [[64, 64, 0]]
    prefix = "modified_" if modified else "ordinary_"
    for k in ("gain", "field_margin", "credited_margin", "finite_margin"):
        cap = bounds["upper"][prefix+k]
        assert cap < 0
        for r, s in zip(grid, grid[1:]):
            assert (s[k]-r[k]-2)*8 <= cap*10**4
