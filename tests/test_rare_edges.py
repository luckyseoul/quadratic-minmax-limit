"""Small exhaustive checks of the rare-edge and simultaneous pricing arguments."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

import pytest


def signs(bits, width):
    return tuple(1-2*((bits >> j) & 1) for j in range(width))


@lru_cache(None)
def tables(n, orientation, tilt):
    """Return maxima, winner products and all opposite-product gaps."""
    edges = tuple(combinations(range(n), 2))
    data = []
    for x in product((-1, 1), repeat=n):
        for s in ((orientation,) if orientation else (1, -1)):
            y = tuple(s*x[i]*x[j] for i, j in edges)
            penalty = tilt*(x[0]+x[1]*x[-1]+x[-2])
            data.append((x, y, penalty))
    states = []
    for bits in range(1 << len(edges)):
        b = signs(bits, len(edges))
        scores = [v+sum(z*t for z, t in zip(b, y)) for x, y, v in data]
        top = max(scores)
        x, winner, _ = data[scores.index(top)]
        gaps = [top-max(t for t, (_, y, _) in zip(scores, data) if y[e] != w)
                for e, w in enumerate(winner)]
        states.append((top, winner, gaps))
        if not orientation:
            continue
        # Track the partition independently of the constrained maxima.
        for threshold in (4, 8):
            near = [a for score, (a, _, _) in zip(scores, data) if top-score < threshold]
            labels = [tuple(x[i]*a[i] for a in near) for i in range(n)]
            outside = n-max(Counter(labels).values())
            cross = {e for e, (i, j) in enumerate(edges) if labels[i] != labels[j]}
            assert cross == {e for e, g in enumerate(gaps) if g < threshold}
            assert n*outside <= 2*len(cross)
            assert len(cross) <= 2*sum(b[e] == winner[e] for e in cross)+6*abs(tilt)
        for e, g in enumerate(gaps):
            added = [max(t+4*h*y[e] for t, (_, y, _) in zip(scores, data))-top
                     for h in (-1, 1)]
            assert sorted(added) == [max(-4, 4-g), 4]
            assert 0 <= sum(added) <= 8*(g < 8)
    return edges, states


@pytest.mark.parametrize("n,template", [(4, 0), (4, 39), (5, 473)])
@pytest.mark.parametrize("orientation,tilt", [(1, 0), (-1, 0), (1, 1), (-1, -2)])
@pytest.mark.parametrize("u,v", [(1, 64), (3, 8), (1, 2)])
def test_charge(n, template, orientation, tilt, u, v):
    edges, states = tables(n, orientation, tilt)
    size = len(edges)
    mass = [u**k*(v-u)**(size-k) for k in range(size+1)]
    received = sent = small = rare = deviation = 0
    for bits, (top, win, gaps) in enumerate(states):
        mask = bits ^ template
        k = mask.bit_count()
        a = mass[k]
        b = signs(bits, size)
        degrees = [0]*n
        for e, (i, j) in enumerate(edges):
            if mask >> e & 1:
                degrees[i] += 1
                degrees[j] += 1
        dev = sum(abs(v*d-(n-1)*u) for d in degrees)
        count = sum(g < 4 for g in gaps)
        uncommon = sum(g < 4 and mask >> e & 1 for e, g in enumerate(gaps))
        assert v*uncommon <= 2*u*count+dev
        small += a*count
        rare += a*uncommon
        deviation += a*dev
        for e, g in enumerate(gaps):
            changed, _, other = states[bits ^ (1 << e)]
            if b[e] == win[e] and 4 <= g < 8:
                sent += a
                assert changed == top-2 and other[e] == g-4
            if g < 4:
                num, den = ((v-u, u) if mask >> e & 1 else (u, v-u))
                incoming = mass[(mask ^ (1 << e)).bit_count()]
                assert incoming*den == a*num
                received += incoming
    assert deviation**2 <= v**(2*size)*n*n*(n-1)*u*(v-u)
    assert v*rare <= 2*u*small+deviation
    assert sent <= received == F(v-u, u)*rare+F(u, v-u)*(small-rare)


@pytest.mark.parametrize("q", [F(1, 2), F(7, 16), F(1, 16), F(1, 1000)])
@pytest.mark.parametrize("sign", [1, -1])
def test_amplitude(q, sign):
    y = [(F(5*sign, 2), q), (F(-5*sign, 2), q), (0, 1-2*q)]
    z = [(2*sign*(1-q), q), (-2*sign*q, 1-q)]
    assert y[0][0] == 5*z[0][0]/(4*(1-q))
    assert sum(a*b for a, b in y[1:])/(1-q) == 5*z[1][0]/(4*(1-q))
    z_scaled = [(F(9, 8)*a, b) for a, b in z]
    for t, _ in y+z_scaled:
        assert sum(b*max(a-t, 0) for a, b in z_scaled) <= sum(b*max(a-t, 0) for a, b in y)


@pytest.mark.parametrize("n,r", [(4, r) for r in range(1, 7)]+[(5, 2), (5, 3)])
def test_pricing(n, r):
    edges, states = tables(n, 0, 0)
    groups = [(S, sum(1 << e for e in S)) for S in combinations(range(len(edges)), r)]
    for bits, (top, win, gaps) in enumerate(states):
        b = signs(bits, len(edges))
        old = [2*x*y for x, y in zip(b, win)]
        prices = [top-states[bits ^ (1 << e)][0] for e in range(len(edges))]
        for S, mask in groups:
            value, new, _ = states[bits ^ mask]
            score = sum(x*y for x, y in zip(b, new))
            assert top-score <= 4*r
            assert all(x == y or g <= 4*r for x, y, g in zip(win, new, gaps))
            group = top-value
            residual = sum(old[e] for e in S)-group
            assert 0 <= residual <= 4*sum(gaps[e] <= 4*r for e in S)
            extra = group-sum(prices[e] for e in S)
            assert -residual <= extra <= 4*sum(gaps[e] <= 4 for e in S)
