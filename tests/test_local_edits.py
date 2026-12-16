"""Exact checks of the exchange certificate for preselected edits."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1] / "evidence/deletion_game_20261215/exact"


def sets(d, r):
    return [sum(1 << i for i in s) for k in range(r+1)
            for s in combinations(range(d), k)]


def bits(s, d):
    return [j for j in range(d) if (s >> j) & 1]


def moves(s, t, d):
    plus, minus = bits(t & ~s, d), bits(s & ~t, d)
    return [s ^ (1 << plus[j] if j < len(plus) else 0)
            ^ (1 << minus[j] if j < len(minus) else 0)
            for j in range(max(len(plus), len(minus)))]


@pytest.mark.parametrize("d,r", [(3, 0), (3, 2), (4, 4), (6, 1), (6, 3), (6, 5),
                                 (9, 2), (11, 3)])
def test_move_decomposition(d, r):
    labels = sets(d, r)
    indicators = {s: np.array([(s >> i) & 1 for i in range(d)]) for s in labels}
    for s in labels:
        for t in labels:
            path = moves(s, t, d)
            assert len(path) <= r
            total = np.zeros(d, dtype=int)
            for a in path:
                assert (a & ~s).bit_count() <= 1 and (s & ~a).bit_count() <= 1
                assert a != s and a in indicators
                total += indicators[a]-indicators[s]
            assert np.array_equal(total, indicators[t]-indicators[s])


@lru_cache(None)
def table(m):
    edges = list(combinations(range(m), 2))
    d = len(edges)
    responses = np.array([[s*x[i]*x[j] for i, j in edges]
                          for x in product([1, -1], repeat=m) if x[0] == 1
                          for s in [1, -1]], dtype=np.int16)
    labels = np.arange(1 << d)
    boards = (1-2*((labels[:, None] >> np.arange(d)) & 1)).astype(np.int16)
    score = boards @ responses.T
    top = score.max(axis=1)
    win = responses[score.argmax(axis=1)]
    # Product disagreements at deficit 4 and 8 for each specified edge.
    variable = []
    for gap in (4, 8):
        good = (score >= top[:, None]-gap).astype(np.int16)
        variable.append(abs(good @ responses) != good.sum(axis=1)[:, None])
    return boards, labels, responses, top, win, variable


@pytest.mark.parametrize("m,a,r", [(4, 7, 1), (4, 9, 3), (5, 0, 2),
                                   (5, 282, 3), (6, 777, 1), (6, 1982, 2)])
@pytest.mark.parametrize("u,v", [(1, 2), (1, 4), (1, 8)])
def test_all_local_certificates(m, a, r, u, v):
    boards, labels, responses, top, win, variable = table(m)
    d = boards.shape[1]
    den = v**d
    assert 12*d*den < 2**63
    mass = np.array([u**x.bit_count()*(v-u)**(d-x.bit_count())
                     for x in range(1 << d)], dtype=np.int64)[labels ^ a]
    assert mass.sum() == den
    allowed = sets(d, r)
    cost = {s: int(mass @ top[labels ^ s]) for s in allowed}
    gain = {s: cost[0]-cost[s] for s in allowed}
    best = max(gain.values())
    # Three feasible fractional lists. Work with numerators of denominator d.
    half = np.zeros(d, dtype=np.int16)
    half[:2*r] = d//2
    third = np.zeros(d, dtype=np.int16)
    third[:min(3*r, d)] = d//3
    frac = []
    for t in [half, third, np.full(d, r, dtype=np.int16)]:
        assert 0 <= t.sum() <= r*d and ((0 <= t) & (t <= d)).all()
        q = (boards*(d-2*t)) @ responses.T
        frac.append((t, d*cost[0]-int(mass @ q.max(axis=1))))
    saw_optimal = False
    for s in allowed:
        idx = labels ^ s
        used = win[idx]
        deficit = top-(used*boards).sum(axis=1)
        assert deficit.min() >= 0 and deficit.max() <= 4*s.bit_count()
        loss = int(mass @ deficit)
        w = 2*(mass @ (used*boards))
        assert loss+sum(w[bits(s, d)]) == gain[s]
        for t, value in frac:
            assert value <= d*loss+w @ t
        order = np.argsort(-w)[:r]
        target = sum(1 << int(i) for i in order if w[i] > 0)
        upper = loss+sum(w[bits(target, d)])
        assert upper >= best
        neighbors = [t for t in allowed if s != t and (t & ~s).bit_count() <= 1
                     and (s & ~t).bit_count() <= 1]
        tolerance = max(0, max(gain[t]-gain[s] for t in neighbors))
        if not tolerance:
            saw_optimal |= gain[s] == best
        residual = {}
        for t in neighbors:
            h = bits(s ^ t, d)
            test = sum(w[i] if t >> i & 1 else -w[i] for i in h)
            diff = test-(gain[t]-gain[s])
            if m < 6 or t == target or t in moves(s, target, d):
                bad = variable[len(h)-1][idx[:, None], h]
                assert 0 <= diff <= 4*(mass @ bad.sum(axis=1))
            residual[t] = diff
        path = moves(s, target, d)
        assert upper-gain[s] == sum(gain[t]-gain[s]+residual[t] for t in path)
        assert upper-gain[s] <= r*(tolerance+max(residual.values()))
    assert saw_optimal


@pytest.mark.parametrize("group", [0, 1])
def test_stopping_can_lose_at_ten(group):
    data = json.loads((ROOT/"prefixes.json").read_text())
    saved = json.loads((ROOT/"distance.json").read_text())
    g = data["groups"][group]
    first, pair = g["prefixes"][:2]
    assert data["q"] == saved["q"] == [1, 16]
    assert first["tested"] == 36 and pair["tested"] == 630
    assert pair["best_cost"] < g["original_cost"] < first["best_cost"]
    best0 = saved["layers"][0]["best_saving"]
    assert F(saved["optimum"]-best0, saved["den"]) == F(g["original_cost"], data["den"])
    gap = F(g["original_cost"]-pair["best_cost"], data["den"])
    assert 0 < gap <= F(saved["layers"][2]["best_saving"]-best0, saved["den"])
