"""Independent checks of the exact coefficient formulas and leading sizes."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import comb, factorial
from pathlib import Path

import pytest

REC = Path(__file__).resolve().parents[1]/"evidence"/"pressure_series_20261216"
TABLE = json.loads((REC/"coefficients.json").read_text())
D = 20


def plus(a, b, scale=1):
    ans = a.copy()
    for j, x in b.items():
        ans[j] = ans.get(j, 0)+scale*x
    return {j: v for j, v in ans.items() if v}


def mul(a, b):
    out = defaultdict(int)
    for i, v in a.items():
        for j, w in b.items():
            if i+j <= D:
                out[i+j] += v*w
    return out


def series(h, coeff):
    assert not h.get(0, 0)
    power = {0: Q(1)}
    out = {}
    for j in range(D+1):
        out = plus(out, power, coeff(j))
        power = mul(power, h)
        if not power:
            break
    return out


def logarithm(h):
    assert h[0] == 1
    return series(plus(h, {0: -1}), lambda i: Q((-1)**(i+1), i) if i else 0)


def exponential(h):
    return series(h, lambda i: Q(1, factorial(i)))


def histograms(n):
    # Fix a positive first star. Enumerate the remaining labelled edges,
    # then factor out global spin reversal, with no orbit sizes or nauty.
    edges = list(combinations(range(1, n), 2))
    spins = [(1,)+x for x in product([-1, 1], repeat=n-1)]
    hist = Counter()
    for signs in product([-1, 1], repeat=len(edges)):
        scores = [sum(x[1:])+sum(s*x[i]*x[j] for s, (i, j) in zip(signs, edges))
                  for x in spins]
        hist[tuple(sorted(Counter(scores).items()))] += 1
    return hist


def formula(n, y, z):
    out = {2: z*comb(n, 2)/2}
    for row in TABLE["terms"]:
        power = row["degree"]
        a = sum(t*comb(n, i) for i, t in enumerate(row["newton"]))
        w = Q(a, factorial(power))*y**row["phase_power"]*z**row["factors"]
        out[power] = out.get(power, 0)+w
    return {i: v for i, v in out.items() if v}


@pytest.mark.parametrize("n", range(2, 8))
@pytest.mark.parametrize("y,z", [(Q(1), Q(-2)), (Q(1, 5), Q(-7, 3)), (Q(0), Q(2, 5))])
def test_direct_double_log(n, y, z):
    hist = histograms(n)
    average = {}
    for values, size in hist.items():
        raw = {k: Q(sum(a**k*m for a, m in values), factorial(k)*2**(n-1))
               for k in range(D+1)}
        log_z = logarithm(raw)
        a = {k: v for k, v in log_z.items() if k % 2 == 0}
        b = {k: y*v for k, v in log_z.items() if k % 2 == 1}
        if y:
            sums = plus(exponential(b), exponential(plus({}, b, -1)))
            a = plus(a, logarithm(plus({}, sums, Q(1, 2))), 1/y)
        average = plus(average, exponential(plus({}, a, z)), Q(size, hist.total()))
    assert logarithm(average) == formula(n, y, z)


@pytest.mark.parametrize("j", range(4, 21, 2))
def test_degree_and_limits(j):
    leading = defaultdict(Q)
    for row in TABLE["terms"]:
        if row["degree"] != j:
            continue
        k, p = row["factors"], row["phase_power"]
        v = len(row["newton"])-1
        assert row["newton"][-1] and 2 <= v <= j//2
        assert 4*k <= j
        assert v+k <= (j//2+p if p else j//2+2)
        if v+k == j//2+p+2:
            leading[k-1] += Q((-1)**(k-1)*row["newton"][-1], factorial(v)*factorial(j))
    assert leading == {e: Q(a) for degree, e, a in TABLE["limits"] if degree == j}


@pytest.mark.parametrize("r", [1, 2, 3])
def test_triangle_leading_term(r):
    term, = [u for u in TABLE["terms"] if (u["degree"], u["phase_power"], u["factors"])
             == (6*r, r, r)]
    assert len(term["newton"]) == 3*r+1
    assert Q(term["newton"][-1], factorial(6*r)*factorial(3*r)) == Q(1, 2*r*6**r)


@pytest.mark.parametrize("n", [4, 5, 7, 10, 19, 173])
def test_four_cycle_and_second_cumulant(n):
    # The fluctuating quartic coefficient of log Z is the sum of all
    # signed 4-cycles. Its variance is exactly their number.
    a = sum(row["newton"][v]*comb(n, v) for row in TABLE["terms"]
            if (row["degree"], row["phase_power"], row["factors"]) == (8, 0, 2)
            for v in range(len(row["newton"])))
    assert Q(a, factorial(8)) == Q(3*comb(n, 4), 2)


def test_ordinary_symmetric_sum():
    unbounded = []
    for row in TABLE["terms"]:
        k, j = row["factors"], row["degree"]
        v = len(row["newton"])-1
        if v+k > j//2+2:
            unbounded.append((j, v+k-j//2-2, k, row["phase_power"]))
    assert unbounded == [(18, 1, 3, 3)]
