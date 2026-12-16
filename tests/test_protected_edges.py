"""Finite algebra checks for the fee, conditional prices and the fixed comparison."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

import numpy as np
import pytest


def inside(mask, e):
    return int((mask >> e) & 1)


def subsets(mask):
    k = mask
    while True:
        yield k
        if k == 0:
            return
        k = (k-1) & mask


@lru_cache(None)
def data(n):
    edges = list(combinations(range(n), 2))
    signs = (1-2*((np.arange(1 << len(edges))[:, None] >> np.arange(len(edges))) & 1))
    products = np.array([[s*x[i]*x[j] for i, j in edges] for s in [1, -1]
                         for x in product([-1, 1], repeat=n) if x[0] == 1])
    score = signs @ products.T
    winner = products[score.argmax(axis=1)]
    best = score.max(axis=1)
    near = (score >= best[:, None]-4).astype(int)
    variable = abs(near @ products) < near.sum(axis=1)[:, None]
    return edges, signs, best, winner, variable


@lru_cache(None)
def cost(n, protected, q):
    edges, _, best, _, _ = data(n)
    out = best.astype(object)*F(1)
    labels = np.arange(len(out))
    for e in range(len(edges)):
        if not inside(protected, e):
            out = out*(1-q)+q*out[labels ^ (1 << e)]
    return out


@pytest.mark.parametrize("n", [2, 3, 4, 7, 43, 208, 99999, 10**7])
def test_average_fee(n):
    x = F(1, n)
    left = (1-2*x)**2
    right = (1-3*x/2)**2*(1-x)
    assert right-left == x*x*(5-9*x)/4 >= 0
    # Even the fee saving on one low-degree vertex may be negative.
    h = (n-1)*(n-2)//2
    if h:
        assert h*h*n > h*h*(n-1)


@pytest.mark.parametrize("q", [F(1, 4), F(1, 8), F(1, 16)])
@pytest.mark.parametrize("fee", [F(1, 1000), F(1, 16), F(1, 4), F(1)])
def test_all_protections_and_signings(q, fee):
    n = 4
    edges, signs, best, win, var = data(n)
    levels = []
    for h in range(len(best)):
        scores = cost(n, h, q)+fee*h.bit_count()
        levels.append(min(scores))
        for e in range(len(edges)):
            mask = 1 << e
            fixed = cost(n, h | mask, q)
            diff = fixed-fixed[np.arange(len(best)) ^ mask]
            mixed = cost(n, h & ~mask, q)
            assert np.array_equal(mixed, fixed-q*diff)
            assert np.array_equal((1-2*q)*diff, mixed-mixed[np.arange(len(best)) ^ mask])
    opt = min(levels)
    assert min(best) <= opt <= levels[0]
    for h, price in enumerate(levels):
        if price != opt:
            continue
        expected = cost(n, h, q)
        for idx in range(len(best)):
            if expected[idx]+fee*h.bit_count() != opt:
                continue
            law = np.array([F(0) if j & h else q**j.bit_count()*
                            (1-q)**(len(edges)-h.bit_count()-j.bit_count())
                            for j in range(len(best))], dtype=object)
            boards = np.arange(len(best)) ^ idx
            assert law.sum() == 1 and law @ best[boards] == expected[idx]
            prices = expected[idx]-expected[idx ^ (1 << np.arange(len(edges)))]
            weights = 2*law @ (signs[boards]*win[boards])
            for e, p in enumerate(prices):
                if inside(h, e):
                    assert p <= -fee/q
                else:
                    assert -fee*(1-2*q)/q <= p <= 0
                assert 0 <= weights[e]-p <= 4*(law @ var[boards, e])
            for i in range(n):
                incident = [e for e, pair in enumerate(edges) if i in pair]
                assert 0 <= sum(weights[incident])
                assert sum(abs(prices[incident])) <= 4*(law @ var[boards][:, incident]).sum()


@pytest.mark.parametrize("m,k", [(16, 1), (24, 2), (32, 4), (64, 8), (256, 32)])
def test_missing_crossings(m, k):
    """Partition bound for a circulant of protected locations."""
    h = {(i, (i+m//2) % m) for i in range(m//2)} if k % 2 else set()
    for j in range(k//2):
        h.update(tuple(sorted((i, (i+j+1) % m))) for i in range(m))
    assert all(sum(i in e for e in h) == k for i in range(m))
    for divisor in [2, 3, 5, 11, m-2, m-1, m]:
        parts = [i//divisor for i in range(m)]
        outside = m-max(parts.count(x) for x in set(parts))
        cross = {(i, j) for i, j in combinations(range(m), 2) if parts[i] != parts[j]}
        assert m*outside <= 2*len(cross)
        assert len(cross & h) <= outside*k
        assert 4*len(cross & h) <= len(cross)


def overrides(all_bits, h, start, budget):
    for s in subsets(all_bits):
        if s.bit_count() > budget:
            continue
        for value in subsets(s):
            if h & s & ~(start ^ value):
                continue  # do not charge for a redundant deterministic edit
            yield s, h | s, (start & ~s) | value


@pytest.mark.parametrize("idx,h", [(0, 0), (7, 1), (11, 5), (32, 26), (41, 42), (63, 47)])
@pytest.mark.parametrize("fee,delta", [(F(1, 64), F(1, 16)), (F(1, 8), F(1, 4))])
def test_auxiliary_reference(idx, h, fee, delta):
    n, q, a = 4, F(1, 8), F(1, 32)
    b = (q-a)/(1-2*a)
    edges, signs, top, win, varies = data(n)
    m, all_bits = len(edges), len(top)-1
    def value(s, protection, board):
        return cost(n, protection, q)[board]+fee*protection.bit_count()+delta*s.bit_count()
    score, s, h0, ref = min((value(*key), *key)
                            for key in overrides(all_bits, h, idx, m))
    assert score <= value(0, h, idx)
    base = cost(n, h0, q)[ref]
    first = F(0)
    for j in subsets(all_bits ^ h):
        z = ref ^ (j & ~s)
        now = cost(n, h0, b)[z]
        first += now*a**j.bit_count()*(1-a)**(m-h.bit_count()-j.bit_count())
        # Price differences with the edge forced to plus or minus.
        new_prices, errors = [], []
        for e in range(m):
            bit = 1 << e
            p0 = cost(n, h0 | bit, q)
            p1 = cost(n, h0 | bit, b)
            k0 = p0[ref & ~bit]-p0[ref | bit]
            k1 = p1[z & ~bit]-p1[z | bit]
            u = int(signs[ref, e])*(1 if h0 & bit else 1-2*q)
            v = int(signs[idx, e])*(1 if h & bit else 1-2*q)
            if s & bit:
                assert (u-v)*k0/2 <= -delta-fee*(not (h & bit))
                assert u*k0 <= 0
            elif not (h & bit):
                assert q*abs(k0) <= delta+fee
            else:
                assert u*k0 <= delta
            new_prices.append(k1)
            errors.append(abs(k1-k0))
        # Compare all lists up to two changes. Sum the *conditional* singleton
        # savings from the very same reference, checking both signs separately.
        law = np.array([F(0) if w & h0 else b**w.bit_count()*
                        (1-b)**(m-h0.bit_count()-w.bit_count())
                        for w in range(1 << m)], dtype=object)
        variable = law @ varies[np.arange(1 << m) ^ z]
        for t, alt_h, alt in overrides(all_bits, h, idx, 2):
            tnow = alt ^ (j & ~t)
            gain = now-cost(n, alt_h, b)[tnow]
            linear = F(0)
            change = s | t
            for e in range(m):
                if inside(change, e):
                    ue = int(signs[z, e])*(1 if inside(h0, e) else 1-2*b)
                    ve = int(signs[tnow, e])*(1 if inside(alt_h, e) else 1-2*b)
                    linear += (ue-ve)*new_prices[e]/2
            residual = 4*sum(variable[e] for e in range(m) if inside(change, e))
            assert gain <= linear+residual
            bound = -delta*s.bit_count()+t.bit_count()*(delta+(delta+fee)/q)
            bound += 2*a*s.bit_count()+2*(j & s).bit_count()
            bound += sum(errors[e] for e in range(m) if inside(change, e))
            assert linear <= bound
    assert first == base
