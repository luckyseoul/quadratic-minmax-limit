"""Algebra and examples supporting the row remainder draft."""
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import erf, exp, isclose, pi, sqrt
from pathlib import Path

import pytest


@pytest.mark.parametrize("m", range(2, 9))
@pytest.mark.parametrize("opposite", (False, True))
def test_row_direction(m, opposite):
    for signs in product((-1, 1), repeat=m):
        k = signs.count(-1)
        ell = sum((x != y) != opposite for x, y in combinations(signs, 2))
        excess = k - Q(ell, m) + Q(m, 2)*opposite - Q(k*k, m)
        assert excess == (Q(1, 2)+Q(2*k*(m-k), m))*opposite
        assert ell == (m*(m-1)//2-k*(m-k) if opposite else k*(m-k))
        for direction in product((-1, 1), repeat=m):
            proj = sum(d for d, x in zip(direction, signs) if x < 0)
            assert proj*proj <= k*k


def hull(lines):
    # Recover the convex envelope by exact intersections, dropping
    # a dominated middle piece until the breakpoints are increasing.
    stack, knots = [], []
    for a in sorted(set(a for a, _ in lines)):
        b = max(d for c, d in lines if c == a)
        while stack:
            x = Q(stack[-1][1]-b, a-stack[-1][0])
            if not knots or x > knots[-1]:
                knots.append(x)
                break
            stack.pop()
            knots.pop()
        stack.append((a, b))
    return stack, knots


@pytest.mark.parametrize("m", range(2, 9))
@pytest.mark.parametrize("shift", [-5, 0, 8])
def test_two_intercepts_and_whole_slope_measure(m, shift):
    states = list(product((-1, 1), repeat=m))

    def score(x):
        return abs(shift+sum((1-2*((3*i+j) % 4 < 2))*x[i]*x[j]
                             for i, j in combinations(range(m), 2))) + abs(sum(x[::2]))

    best = max(states, key=score)
    lines = [(sum(a*b for a, b in zip(x, best)),
              score(x)-score(best)+sum((2*(i % 4)-3)*a for i, a in enumerate(x)))
             for x in states]
    stack, knots = hull(lines)
    assert stack[0][0] == -m and stack[-1][0] == m
    assert stack[0][1]+stack[-1][1] == 0
    masses = [Q(b[0]-a[0], 2*m) for a, b in zip(stack, stack[1:])]
    assert sum(masses) == 1
    # Scale the direction by sqrt(m) so all slopes are integers.
    for x in knots + [knots[0]-3, knots[-1]+3, Q(0)]:
        assert max(a*x+b for a, b in lines) == m*sum(
            p*abs(x-y) for p, y in zip(masses, knots))


def density(w, b):
    return exp(-b*b/(2*w))/sqrt(2*pi*w)


def folded(w, b):
    if not w:
        return abs(b)
    return 2*w*density(w, b)+b*erf(b/sqrt(2*w))


def kernel(w, d):
    assert d >= folded(w, 0)
    lo, hi = 0, d
    for _ in range(70):
        mid = (lo+hi)/2
        if folded(w, mid) < d:
            lo = mid
        else:
            hi = mid
    return density(w, hi)


@pytest.mark.parametrize("w", [0.01, 0.05, 0.25, 0.7, 1, 4])
def test_folded_normal_curvature(w):
    pts = [sqrt(w)*k/12 for k in range(61)]
    d = [folded(w, b) for b in pts]
    y = [density(w, b) for b in pts]
    slopes = [(v-u)/(b-a) for u, v, a, b in zip(y, y[1:], d, d[1:])]
    assert -1/(2*w) <= slopes[0] < slopes[-1] < 0
    assert all(a < b for a, b in zip(slopes, slopes[1:]))
    assert kernel(w, sum(d)/len(d)) < sum(y)/len(y)
    for b, s in zip(pts, y):
        h = w*1e-5
        assert isclose((folded(w+h, b)-folded(w-h, b))/(2*h), s,
                       rel_tol=1e-7, abs_tol=2e-9)
        assert isclose(kernel(w, folded(w, b)), s, abs_tol=1e-10)


@pytest.mark.parametrize("m", [2, 3, 9, 31, 10**6])
@pytest.mark.parametrize("v", [Q(15, 49), Q(63, 961), Q(4)])
def test_extra_scalar_and_survivor_variance(m, v):
    for h in [v/16, v/2, v]:
        a2 = 1+h/((m-1)*(1+v))
        z = v*(m+1)*m/2
        assert z-h*m/2 >= v*m*(m-1)*a2/2
        assert h/(m-1)-h/m == h/(m*(m-1))


@pytest.mark.parametrize("den", [16, 64])
def test_marked_departure_from_zero_transfer(den):
    # This is an example only. The theorem includes an asymptotic allowance.
    data = Path(__file__).resolve().parents[1]/"evidence"/"marked_row_20261216"
    minima = json.loads((data/"minima.json").read_text())
    value = {r["n"]: r["minimum"]/minima["scale"]
             for r in minima["minima"] if r["modified"] and r["den"] == den}
    records = json.loads((data/"payoff.json").read_text())
    game = next(g for g in records["games"] if g["modified"] and g["den"] == den)
    v = (den/(den-2))**2-1
    for r in game["values"][1:]:
        h = v*r["step"]/game["steps"]
        end = (r["gain"]+r["survive"])/records["scale"]
        d = (end-value[9])/3
        bonus = 3*folded(h, d)-3*d
        assert 0 < bonus < value[10]-end
        # At the first eighth the credited order-ten score still
        # exceeds the first-order goal at 1/16. Full transfer misses it.
        if r["step"] == 1 and den == 16:
            assert 3*folded(h, d) > 3*value[10]/20
        if r["step"] == game["steps"]:
            assert 3*folded(h, d) < 3*value[10]/20
