"""Finite checks for weighted responses, edit prefixes and noisy deletion.

Use only the standard library, NumPy and pytest. The two small-order
class tables are inputs. Their creation uses pynauty separately.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
from random import Random
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"evidence/deletion_game_20261215"
sys.path.insert(0, str(ROOT/"scripts"))
try:
    from deletion_game_common import as_matrix, delete, edges, flip, one_flip_sums, respond
    from deletion_game_interval import signature, transform, trials
finally:
    sys.path.pop(0)


def lines(a, i, w):
    indices = [j for j in range(len(a)) if i != j]
    rows = set()
    for u in product((-1, 1), repeat=len(a)-2):
        x = dict(zip(indices, (*u, 1), strict=True))
        q = sum(w[j]*w[k]*x[j]*x[k]*(1-2*((a[j] >> k) & 1))
                for j, k in combinations(indices, 2))
        b = sum(w[j]*x[j]*(1-2*((a[i] >> j) & 1)) for j in indices)
        rows.add((abs(q), abs(b)))
    return sorted(rows)


def envelope(z, t):
    best = max(a+t*b for a, b in z)
    slopes = [b for a, b in z if a+t*b == best]
    return best, min(slopes), max(slopes)


def switches(z):
    # Try all intersections, independently of the training hull code.
    ts = {F(a-c, d-b) for (a, b), (c, d) in combinations(z, 2)
          if b != d and (a-c)*(d-b) > 0}
    out = {}
    for t in ts:
        _, low, high = envelope(z, t)
        if low < high:
            out[t] = high-low
    return out


def board(n, seed):
    rng = Random(seed)
    a = (0,)*n
    for e in edges(n):
        if rng.getrandbits(1):
            a = flip(a, *e)
    return a


@pytest.mark.parametrize("n", range(3, 8))
@pytest.mark.parametrize("seed", [0, 3, 5, 17])
def test_switches_and_ties(n, seed):
    a = board(n, seed)
    best, _, least, saved = respond(a)
    for j in range(n):
        z = lines(a, j, [1]*n)
        f, h, _ = envelope(z, 1)
        g, _, initial = envelope(z, 0)
        assert (f, h, f-g) == (best, least[j], saved[j])
        events = [(s, jump) for s, jump in switches(z).items() if s < 1]
        assert sum(s*v for s, v in events) == h-(f-g)
        assert sum((1-s)*v for s, v in events) == f-g-initial
        assert (h == f-g) == (f-g == initial)
    assert sum(least) <= 2*best


@pytest.mark.parametrize("r", [3, 4, 10])
@pytest.mark.parametrize("seed", range(6))
def test_integrated_pareto_identity(r, seed):
    n = 5
    a = board(n, seed)
    floor = F(r-1, r)
    w = [F(9+((j*11+3*seed) % 8), 12) for j in range(n)]
    for i in range(n):
        z = lines(a, i, w)
        first, _, b0 = envelope(z, 0)
        low, _, _ = envelope(z, floor)
        events = switches(z)
        # Integrate each distinct winning line on a disjoint interval.
        def tail(x):
            return (floor/x)**r if x else F(0)

        def first_moment(x):
            return x*tail(x)/floor if x else F(0)

        points = [floor, *sorted(s for s in events if s > floor), None]
        value = field = F(0)
        for l, u in zip(points, points[1:]):
            y, _, b = envelope(z, l)
            value += (y-l*b)*(tail(l)-tail(u))
            field += b*(first_moment(l)-first_moment(u))
        value += field
        d = value-first
        assert field == r*(value-low)
        assert field-d == (r-1)*(d-b0) - r*sum(max(floor-s, 0)*v for s, v in events.items())
        assert field-d == sum(s*min(1, tail(s))*v for s, v in events.items())
        assert 0 <= field-d <= (r-1)*(d-b0)


@pytest.mark.parametrize("n", [4, 5, 6, 7])
def test_labeled_shells(n):
    with np.load(DATA/f"exact/polynomials_{n}.npz") as data:
        for i in {0, len(data["reps"])//2, len(data["reps"])-1}:
            a = tuple(map(int, data["reps"][i]))
            for k in range(4):
                assert sum(respond(b)[0] for _, b in trials(a, k)) == data["coeff"][k, i]


@pytest.mark.parametrize("n", [7, 8, 9, 10])
def test_restriction_first_shell(n):
    a = board(n, 85)
    raw, totals = one_flip_sums(a)
    for i in range(n):
        b = delete(a, i)
        assert raw[i] == respond(b)[0]
        assert totals[i] == sum(respond(flip(b, *e))[0] for e in edges(n-1))


@pytest.mark.parametrize("n", [4, 5, 6, 7, 8, 9, 10])
def test_joint_law(n):
    info = json.loads((DATA/f"exact/games_{n}.json").read_text())
    with np.load(DATA/f"exact/polynomials_{n}.npz") as data:
        d = comb(n, 2)
        assert sum(map(int, data["sizes"])) == 1 << (d-n+1)
        assert np.array_equal(data["coeff"], data["coeff"][::-1])
        for r in info["rates"]:
            u, v = r["q"]
            assert r["den"] == v**d
            for item in r["games"]:
                joint = item["score_tie_min_saving"]
                assert sum(t for _, _, _, t in joint) == n*v**d
                assert all(0 <= b <= h <= n-1 for _, h, b, _ in joint)
                assert sum(f*t for f, _, _, t in joint) == n*r["min"]
                assert sum(b*t for _, _, b, t in joint) == sum(item["saving"])
                assert sum(w for _, w in item["winning_pairs"]) == v**d
                assert sum(w for _, w in item["adaptive_saving"]) == v**d
                direct = sum(int(c)*u**k*(v-u)**(d-k)
                             for k, c in enumerate(data["coeff"][:, item["idx"]]))
                assert direct == r["min"]


@pytest.mark.parametrize("d", [1, 3, 6, 10, 36, 45])
def test_interval_change_of_variable(d):
    matrix = transform(d, 31, 33, 512)
    for k in {0, 1, d//2, d-1, d}:
        for z in (0, 1, 7, 81):
            assert sum(c*z**j for j, c in enumerate(matrix[k])) == (
                (31+33*z)**k*(481+479*z)**(d-k))
        assert matrix[k, -1] == 33**k*479**(d-k)


def test_ranked_paths_from_both_deletions():
    data = json.loads((DATA/"exact/distance.json").read_text())
    ranks = json.loads((DATA/"exact/prefixes.json").read_text())
    span = json.loads((DATA/"exact/interval.json").read_text())
    assert span["tested"] == [10*comb(36, k) for k in range(5)]
    assert span["first_strictly_worse"] == 360 and span["total_repairs"] == 100
    assert data["full_index"] == span["full"] and span["reaches"] == data["good_classes"]
    with np.load(DATA/"exact/polynomials_9.npz") as stored:
        signatures = [signature(tuple(map(int, a))) for a in stored["reps"]]
    goal = signatures[data["good_classes"][0]]
    assert signatures.count(goal) == 1
    for group in ranks["groups"]:
        a = delete(data["full"], group["deletion"])
        assert signature(a) == signatures[group["root"]]
        assert len(group["repairs"]) == 10
        for path in group["repairs"]:
            b = a
            for e in path:
                b = flip(b, *edges(9)[e])
            assert signature(b) == goal
        for k, row in enumerate(group["prefixes"], 1):
            partial = Counter(t for path in group["repairs"] for t in combinations(path, k))
            assert len(partial) == row["extendible"]
            assert row["tested"] == comb(36, k)
        _, pairs, triples = group["prefixes"]
        assert pairs["optimal"] == 1 and pairs["optimal_and_extendible"] == 0
        assert pairs["rank_interval"] == [2, 15] and triples["rank_interval"] == [85, 124]


def test_order_16_pair_is_a_symmetry():
    _, _, *full = map(int, (DATA/"large/bank.txt").read_text().splitlines()[1].split())
    a = delete(full, 15)
    changed = flip(flip(a, 0, 5), 4, 5)
    p = [0, 14, 3, 2, 4, 5, 7, 6, 9, 8, 11, 10, 13, 12, 1]
    w = np.array([-1 if j in (5, 6, 7, 10, 11) else 1 for j in range(15)])
    assert sorted(p) == list(range(15))
    assert np.array_equal(as_matrix(changed), as_matrix(a)[np.ix_(p, p)]*np.outer(w, w))
    assert edges(15)[4] == (0, 5) and edges(15)[50] == (4, 5)
