"""Independent checks of the two-round game, its projection and adaptive prices."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from math import comb, log
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import deletion_game_preview_report as report  # noqa: E402

GAMES = ROOT / "evidence/early_flips_20261216"
EXACT = ROOT / "evidence/deletion_game_20261215/exact"


@lru_cache(None)
def table(n):
    """Direct response on every labeled board, including all deletions."""
    edges = tuple(combinations(range(n), 2))
    m = len(edges)
    states = np.arange(1 << m)
    bits = (states[:, None] >> np.arange(m)) & 1
    signs = 1-2*bits
    spin = np.array([[x[i]*x[j] for i, j in edges]
                     for x in product((-1, 1), repeat=n) if x[-1] == 1])
    full = abs(signs @ spin.T).max(axis=1)
    left = np.column_stack([abs((signs*[i not in e for e in edges]) @ spin.T).max(axis=1)
                            for i in range(n)])
    return states, edges, bits, full, left


def heat(values, p):
    """Numerator of independent flip convolution, in Python integers."""
    x = values.astype(object)
    for j in range(len(x).bit_length()-1):
        x = (p.denominator-p.numerator)*x+p.numerator*x[np.arange(len(x)) ^ (1 << j)]
    return x


def weights(bits, p):
    return np.prod(np.where(bits, p.numerator, p.denominator-p.numerator).astype(object),
                   axis=1)


def denom(bits, p):
    return p.denominator**bits.shape[1]


def code(row, edges):
    return sum(int((row[i] >> j) & 1) << k for k, (i, j) in enumerate(edges))


@pytest.mark.parametrize("j", range(5))
def test_exact_by_labeled_convolution(j):
    """No class labels used in computing the two-stage expectations."""
    item = [x for x in json.loads((GAMES/"exact.json").read_text()) if x["n"] == 5][j]
    n, q = 5, F(item["q"])
    states, edges, mask, f, c = table(n)
    archive = json.loads((EXACT/"games_5.json").read_text())
    start, = [g for z in archive["rates"] if F(*z["q"]) == q
              for g in z["games"] if g["idx"] == item["idx"]]
    idx = code(start["masks"], edges)
    s, d = heat(f, q), denom(mask, q)
    assert s[idx] == min(s)
    base = states ^ idx
    y = f[:, None]-c
    at = heat(y, q)
    assert F(3*s[idx], 2*n*d) == F(item["target"])
    var, star, rest = F(0), F(0), F(0)
    for row in item["vertices"]:
        i = row["vertex"]
        mean = F(at[idx, i], d)
        assert mean == F(row["saving"])
        var += F(weights(mask, q) @ (y[base, i]**2).astype(object), d)-mean**2
        incident = retained = F(0)
        for e, pair in enumerate(edges):
            value = F(at[idx ^ (1 << e), i]-at[idx, i], d)
            z = q*(1-q)*value**2/(1-2*q)**2
            if i in pair:
                incident += z
            else:
                retained += z
        assert F(row["row_variance"]) == incident
        assert F(row["surviving_variance"]) == retained
        star += incident
        rest += retained
    assert var/n == F(item["variance"])
    assert (var-star-rest)/n == F(item["remainder"])
    assert len(item["points"]) == 6
    for point in item["points"]:
        a, b = F(point["a"]), F(point["b"])
        assert a+b-2*a*b == q
        h, d2 = heat(f, b), denom(mask, b)
        old = heat(c, b).min(axis=1)
        prob = weights(mask, a)
        assert F(prob @ (h-old)[base], denom(mask, a)*d2) == F(point["saving"])
        assert F(s[idx], d) == F(point["score"])
        assert F(min(h), d2) == F(point["conditional_full_min"])
        assert F(min(old), d2) == F(point["residual_min"])
        assert F(point["excess_over_increment"]) == F(point["saving"])-F(min(h)-min(old), d2)


@pytest.mark.parametrize("n,index", [(4, 11), (5, 0), (5, 176), (5, 419)])
@pytest.mark.parametrize("q", [F(1, 64), F(1, 16)])
@pytest.mark.parametrize("div", [1, 2, 4])
def test_projection_and_policy(n, index, q, div):
    states, edges, bits, full, old = table(n)
    a = q/div
    b = (q-a)/(1-2*a)
    lam = (1-2*b)**2*a*(1-a)/(q*(1-q))
    assert lam == 1-b*(1-b)/(q*(1-q))
    z = full[:, None]-old
    d = denom(bits, q)
    neighbors = index ^ (1 << np.arange(len(edges)))
    A = heat(full, q)
    C = heat(old, q)
    p = (C[index]-C[neighbors]).T
    for i in range(n):
        assert all(p[i, e] == 0 for e, pair in enumerate(edges) if i in pair)
    baseline = C[index].max()-C[index]
    labels, gain = report.linear(bits, baseline, p, d, int(64*q), div)
    qlaw = weights(bits, q)*F(1, d)
    alaw = weights(bits, a)*F(1, denom(bits, a))
    y = z[states ^ index].astype(object)
    mean = qlaw @ y
    diff = p-(A[index]-A[neighbors])
    centered = (bits.astype(object)-q)
    assert np.array_equal((qlaw[:, None]*centered).T @ y*(1-2*q), diff.T*q*(1-q)/d)
    # Exact prediction by keeping the mean and only the first-degree terms.
    linear = mean+(bits.astype(object)-a) @ diff.T/((1-2*a)*d)
    assert np.array_equal(labels, linear.argmax(axis=1))
    chosen = baseline.argmax()
    np.testing.assert_allclose(gain, (linear.max(axis=1)-linear[:, chosen]).astype(float),
                               atol=1e-13, rtol=1e-13)
    h = heat(z, b)[states ^ index]*F(1, denom(bits, b))
    assert np.array_equal(mean, alaw @ h)
    proj = mean+centered @ diff.T/((1-2*q)*d)
    residual = y-proj
    assert ((qlaw[:, None]*centered).T @ residual == 0).all()
    var = qlaw @ ((y-mean)**2)
    degree = qlaw @ ((proj-mean)**2)
    shared = alaw @ ((h-mean)**2)
    assert (lam*degree <= shared).all()
    assert (shared <= lam*degree+lam**2*(var-degree)).all()
    # Full expansion in products of distinct bits, using unnormalized factors.
    series = np.zeros(n, dtype=object)
    coeff = qlaw[:, None]*y
    for i in range(len(edges)):
        low = states[bits[:, i] == 0]
        high = low ^ (1 << i)
        lo, hi = coeff[low], coeff[high]
        coeff[low], coeff[high] = lo+hi, (1-q)*hi-q*lo
    assert np.array_equal(coeff[0], mean)
    for k in range(1, len(edges)+1):
        terms = coeff[bits.sum(axis=1) == k]
        series += lam**k*(terms**2).sum(axis=0)/(q*(1-q))**k
    assert np.array_equal(series, shared)
    centered_resid = residual-residual.sum(axis=1, keepdims=True)/n
    bound_sq = lam**2*(qlaw @ (centered_resid**2)).sum()
    assert (alaw @ (h.max(axis=1)-linear.max(axis=1)))**2 <= bound_sq
    assert (alaw @ (h.max(axis=1)-report.choose(h, labels)))**2 <= 4*bound_sq


@pytest.mark.parametrize("order,p", [(4, F(1, 16)), (4, F(2, 7)), (5, F(1, 8))])
@pytest.mark.parametrize("drop", [(0,), (1, 3)])
def test_entropy_and_generator(order, p, drop):
    states, edges, bits, full, _ = table(order)
    keep = [all(i not in pair for i in drop) for pair in edges]
    x = np.array([[s[i]*s[j] for i, j in edges]
                  for s in product((-1, 1), repeat=order)])
    saving = full-abs(((1-2*bits)*keep) @ x.T).max(axis=1)
    bound = order*len(drop)
    assert (saving >= 0).all() and (saving <= bound).all()
    for data in [saving, np.minimum(saving, 2)]:
        den = denom(bits, p)
        h = heat(data, p)
        second = heat(data**2, p)
        assert min(h) > 0
        adjacent = states[:, None] ^ (1 << np.arange(len(edges)))
        delta = h[adjacent]-h[:, None]
        assert abs(delta).max() <= 4*den
        sums = (delta**2).sum(axis=1)
        assert (p*(1-p)*sums <= (1-2*p)**2*(den*second-h*h)).all()
        for j in states:
            assert float(F(sums[j], h[j]**2)) <= (
                float((1-2*p)**2/(2*p*p*(1-p)**2))*log(bound*den/h[j])+1e-12)
        # Differentiate the product kernel (time derivative dp/ds = -(1-2p)).
        count = bits.sum(axis=1).astype(object)
        derivative = (2*p-1)*weights(bits, p)*(count/p-(len(edges)-count)/(1-p))
        for j in [0, 4, 17, len(states)-1]:
            change = derivative @ data[states ^ j].astype(object)
            assert change == -delta[j].sum()
            for k in [2, 3, 7]:
                lhs = k*h[j]**(k-1)*change+(h[adjacent[j]]**k-h[j]**k).sum()
                rhs = sum((h[j]+d)**k-h[j]**k-k*h[j]**(k-1)*d for d in delta[j])
                assert lhs == rhs >= 0


@pytest.mark.parametrize("idx", [0, 3, 27, 51])
@pytest.mark.parametrize("q,a", [(F(1, 8), F(1, 32)), (F(1, 16), F(1, 32))])
def test_marks_signs_and_edit_prices(idx, q, a):
    n = 4
    states, edges, bits, f, _ = table(n)
    b = (q-a)/(1-2*a)
    tail = heat(f, b)*F(1, denom(bits, b))
    initial = heat(f, q)*F(1, denom(bits, q))
    first = weights(bits, a)*F(1, denom(bits, a))
    mark = weights(bits, 2*a)*F(1, denom(bits, 2*a))
    cols = 1 << np.arange(len(edges))
    assert first @ tail[states ^ idx] == initial[idx]
    for e, bit in enumerate(cols):
        x = states ^ idx
        price = tail[x]-tail[x ^ bit]
        other = x ^ (states & bit)
        k = (tail[other]-tail[other ^ bit])/(1-2*b)
        base = initial[idx]-initial[idx ^ bit]
        assert np.array_equal(price, (1-2*b)*(1-2*bits[:, e])*k)
        assert first @ k == base/(1-2*q)
        assert np.array_equal(k, k[states ^ bit])
        for fbit in cols:
            if fbit != bit:
                assert (abs(price[states ^ fbit]-price) ==
                        (1-2*b)*abs(k[states ^ fbit]-k)).all()
        averages = []
        for j in states:
            hidden = (states & j) == states
            conditional = price[hidden].sum()/int(hidden.sum())
            if j & bit:
                assert conditional == 0
            else:
                assert conditional == (1-2*b)*k[hidden].sum()/int(hidden.sum())
            averages.append(conditional)
        assert mark @ np.array(averages, dtype=object) == base
        assert (first @ (price-(1-2*b)*k)) == -2*a*base/(1-2*a)


@pytest.mark.parametrize("n", [10, 15, 18, 20, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32])
def test_record_widths(n):
    m, k = report.sizes(n)
    assert m > 1 and k > 1 and k % 2 == 0
    assert k*comb(n, 2) < 2**16 and k*(n-1) < 2**16
    assert k*n*(n-1)**2 < 2**32
    assert n*64 < 2**16
    assert m*k < 1_000_000 or n < 19


def test_split_covariance():
    v = np.array([[1, 2], [2, 0], [4, 2], [3, 1]], float)
    w = np.array([[0, 1], [2, 3], [2, 2], [1, 4]], float)
    expected = np.mean([(v[i]-v[j])*(w[i]-w[j])/2
                        for i, j in combinations(range(len(v)), 2)], axis=0)
    np.testing.assert_allclose(report.pair_stats(v, w), expected, atol=1e-14)
