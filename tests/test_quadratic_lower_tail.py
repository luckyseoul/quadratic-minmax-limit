"""Exact checks for the entropy coupling and simple-path estimates."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod

import pytest


@pytest.mark.parametrize("weights,odd,a,mu,delta,top,root,den", [
    ((1, 2, 3, 4, 4, 3, 2, 1), (112, 174, 174, 130, 70, 24, 4),
     F(14, 15), F(1), F(1), F(4241, 1000), F(1457, 1000), 750),
    ((1, 2, 3, 4, 5, 6, 6, 5, 4, 3, 2, 1),
     (352, 622, 766, 780, 690, 532, 350, 190, 80, 24, 4),
     F(88, 91), F(1707, 2000), F(1, 2), F(10662, 1000), F(3266, 1000), 30000),
])
def test_rational_exponent(weights, odd, a, mu, delta, top, root, den):
    # Independently count ordered pairs of depths and possible common tails.
    t = defaultdict(int)
    norm = sum(w*w for w in weights)
    for i, u in enumerate(weights):
        for j, v in enumerate(weights):
            for m in range(min(i, j)+1):
                t[i+j-2*m] += u*v
    assert tuple(t[l] for l in range(1, 2*len(weights)-1, 2)) == odd
    assert F(t[1], 2*norm) == a
    r = sum(F(t[l]**2, norm**2*(l+1)) for l in t if l >= 3 and l % 2)
    assert r < top and top/(2*delta) < root**2
    assert F(1415, 1000)**2 > 2 and 2*F(707, 1000)**2 < 1
    assert mu == (1 if delta == 1 else (1+F(707, 1000))/2)
    gap = a*mu-F(11, 14)
    assert gap > 0 and gap**2*den > 2*(F(1415, 1000)*a+root)**2


def signs(k):
    return product((-1, 1), repeat=k)


def couple(distribution, order):
    """Return exact joint law of the fair bits and prescribed output bits."""
    law = {((), ()): F(1)}
    for e in order:
        nxt = defaultdict(F)
        for (j, y), p in law.items():
            rows = [(x[e], prob) for x, prob in distribution.items()
                    if tuple(x[i] for i in order[:len(y)]) == y]
            mean = sum(t*v for t, v in rows)/sum(v for _, v in rows)
            for fair in (-1, 1):
                change = max(-fair*mean, F(0))
                assert -2*fair*change == mean-abs(mean)*fair
                if change:
                    nxt[j+(fair,), y+(-fair,)] += p*change/2
                if change != 1:
                    nxt[j+(fair,), y+(fair,)] += p*(1-change)/2
        law = nxt
    return law


@pytest.mark.parametrize("bias", [-1, F(-1, 2), F(1, 3), 1])
def test_cycle_coupling_and_reveal(bias):
    # Free graph C4. Its path opposite one edge uses the other three.
    dist = {x: (F(1)+bias*prod(x))/16 for x in signs(4) if 1+bias*prod(x)}
    for order in permutations(range(4)):
        law = couple(dist, order)
        inp, out = defaultdict(F), defaultdict(F)
        for (j, y), mass in law.items():
            inp[j] += mass
            out[tuple(y[order.index(i)] for i in range(4))] += mass
        assert inp == {x: F(1, 16) for x in signs(4)}
        assert out == dist
        for i in range(4):
            direct = sum(p*j[i]*y[i] for (j, y), p in law.items())
            long = sum(p*y[i]*prod(j[:i]+j[i+1:]) for (j, y), p in law.items())
            assert direct == (1-abs(bias) if i == 3 else 1)
            assert long == (bias if i == 3 else 0)


@pytest.mark.parametrize("seed", [0, 2, 5, 7])
def test_nonsymmetric_disorder_law(seed):
    raw = {x: (seed+sum((2*i+1)*v for i, v in enumerate(x))) % 9 for x in signs(4)}
    dist = {x: F(p, sum(raw.values())) for x, p in raw.items() if p}
    for order in [(1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2), (0, 1, 2, 3)]:
        law = couple(dist, order)
        inp, out = defaultdict(F), defaultdict(F)
        for (j, y), mass in law.items():
            inp[j] += mass
            out[tuple(y[order.index(i)] for i in range(4))] += mass
        assert inp == {x: F(1, 16) for x in signs(4)}
        assert out == dist
        for i in range(3):
            assert sum(p*y[i]*prod(j[:i]+j[i+1:]) for (j, y), p in law.items()) == 0


def paths(graph, x, r, avoid=()):
    yield (x,)
    if r:
        for z in graph[x]:
            if z not in avoid:
                for tail in paths(graph, z, r-1, avoid+(x,)):
                    yield (x,)+tail


def edges(p):
    return frozenset(tuple(sorted((i, j))) for i, j in zip(p, p[1:]))


# These graphs have square degrees, so even the individual path weights
# have exact rational representatives. The second has four leaves.
graphs = [
    {i: set(range(5))-{i} for i in range(5)},
    {i: set(range(4))-{i} | {4+i} for i in range(4)}
    | {4+i: {i} for i in range(4)},
]


def root(g, v):
    return {1: 1, 4: 2}[len(g[v])]


def amplitude(g, p):
    return F(1, prod(root(g, v) for v in p[:-1]))


@pytest.mark.parametrize("g", graphs)
@pytest.mark.parametrize("i,j", [(0, 0), (0, 1), (0, 4), (1, 4)])
def test_tree_expansion(g, i, j):
    w = (2, 3, 5, 7)
    k = len(w)-1
    actual = defaultdict(F)
    for p, q in product(paths(g, i, k), paths(g, j, k)):
        if p[-1] != q[-1]:
            continue
        u, v = edges(p), edges(q)
        if len(u | v)+1 == len(set(p+q)):
            actual[u ^ v] += (w[len(p)-1]*amplitude(g, p)
                              * w[len(q)-1]*amplitude(g, q))
    expected = defaultdict(F)
    for p in paths(g, i, 2*k):
        if p[-1] != j:
            continue
        length = len(p)-1
        for h, meeting in enumerate(p):
            depth = max(h, length-h)
            if depth > k:
                continue
            weight = F(root(g, meeting), prod(root(g, v) for v in p))
            assert weight**2 == amplitude(g, p)**2*len(g[meeting])/len(g[j])
            for tail in paths(g, meeting, k-depth, p):
                m = len(tail)-1
                expected[edges(p)] += w[h+m]*w[length-h+m]*weight*amplitude(g, tail)**2
    assert actual == expected


@pytest.mark.parametrize("g", graphs)
def test_path_weight_and_reversal(g):
    for length in (1, 3, 5):
        total = F(0)
        for i in g:
            for p in paths(g, i, length):
                if len(p) != length+1:
                    continue
                total += amplitude(g, p)**2
                h_weights = [F(root(g, x), prod(root(g, z) for z in p)) for x in p]
                assert h_weights[-1] == amplitude(g, p)
                assert h_weights[0] == amplitude(g, p[::-1])
                for w in h_weights:
                    assert w*w <= amplitude(g, p)**2*len(g)/min(map(len, g.values()))
        assert total <= len(g)


@pytest.mark.parametrize("n", [4, 5])
def test_orthogonality_and_reveal_probability(n):
    pair = (0, 1)
    es = tuple(combinations(range(n), 2))
    paths3 = [edges((0, i, j, 1)) for i, j in permutations(range(2, n), 2)]
    assert len(paths3) == len(set(paths3))
    assert all(pair not in path for path in paths3)
    # Count positions in the joint relative order on each path plus its chord.
    assert all(sum(order[-1] == pair for order in permutations(tuple(path)+(pair,))) == 6
               for path in paths3)
    for subset in (paths3, paths3[::2]):
        scores = []
        for x in signs(len(es)):
            j = dict(zip(es, x, strict=True))
            scores.append(sum((r+1)*prod(j[e] for e in path)
                              for r, path in enumerate(subset)))
        assert sum(scores) == 0
        assert sum(s*s for s in scores) == len(scores)*sum((r+1)**2 for r in range(len(subset)))
