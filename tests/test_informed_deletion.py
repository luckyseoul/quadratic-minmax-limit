"""Deterministic finite checks of the noise, resampling and shared deletion arguments."""

from fractions import Fraction
from itertools import product
from math import comb

import numpy as np
import pytest
from numpy.testing import assert_allclose


def cube(n):
    return np.array(list(product((-1, 1), repeat=n)), dtype=np.int64)


def products(n):
    x = cube(n)
    j, k = np.triu_indices(n, 1)
    return x[:, j] * x[:, k]


def integral_weights(m, p):
    """Weights of the product law with integer numerators p and denominator m."""
    return np.prod(np.where(cube(len(p)) > 0, p, m - np.array(p)), axis=1)


@pytest.mark.parametrize("part", range(16))
def test_all_noisy_graphs_and_markings_on_five_vertices(part):
    # 3^10 boards. Each edge is unobserved, positive or negative.
    # At fixed orientation use a nonconstant potential and hard constraints.
    n = 5
    y = products(n)
    cuts = y[: 1 << (n - 1)] < 0
    allowed = y[[0, 1, 3, 5, 7, 9, 10, 11, 12, 14, 15]]
    V = np.array([0, 88, 86, -99, 85, 90, 90, 88, 89, 91, 87])
    for graph in cube(10)[part::16]:
        present = graph > 0
        k = int(present.sum())
        # Hamming distances between the observations of prescribed states.
        signed = np.vstack([y[:16], -y[:16]])[:, present]
        distances = np.count_nonzero(signed[0] != signed[1:], axis=1)
        assert distances.min() == min(
            cuts[1:, present].sum(axis=1).min(), (~cuts[:, present]).sum(axis=1).min()
        )
        fair = cube(k)
        scores = fair @ allowed[:, present].T + V
        winner = allowed[np.argmax(scores, axis=1)]
        deficit = scores.max(axis=1, keepdims=True) - scores
        best_abs = np.abs(fair @ y[:, present].T).max(axis=1)
        contribution = fair * winner[:, present]
        unstable = {}
        for d in (4, 8):
            candidates = (deficit < d).astype(int)
            # Columns on which both spin products occur.
            unstable[d] = np.abs(candidates @ allowed) < candidates.sum(axis=1, keepdims=True)
            crossing = unstable[d][:, present]
            pos = crossing & (contribution == 1)
            assert np.all(crossing.sum(axis=1) <= 2 * (pos.sum(axis=1) + best_abs))
            if d == 4:
                assert pos.sum() <= contribution.sum() <= best_abs.sum()
        for j in range(k):
            flip = np.arange(2**k) ^ (1 << (k - 1 - j))
            plus = contribution[:, j] == 1
            inside = unstable[4][:, present][:, j]
            outer = unstable[8][:, present][:, j] & ~inside
            assert np.all(contribution[flip[plus & inside], j] == 1)
            assert np.all(inside[flip[plus & outer]])


@pytest.mark.parametrize("n", [4, 5, 6, 7, 8])
def test_graph_cut_reconstruction_and_two_state_obstruction(n):
    y = products(n)[: 2 ** (n - 1)]
    a, b = np.triu_indices(n, 1)
    k = n // 2
    same = (a < k) == (b < k)
    bridges = b - a == k
    matching = (a % 2 == 0) & (b == a + 1) & (b < k)
    candidates = (same, same | bridges, ~same, ~same | matching)
    for index, graph in enumerate(candidates):
        cuts = y[:, graph] < 0
        observed = np.vstack([y[:, graph], -y[:, graph]])
        delta = np.count_nonzero(observed[1:] != observed[0], axis=1)
        gap = min(cuts[1:].sum(axis=1).min(), (~cuts).sum(axis=1).min())
        assert gap == delta.min()
        # At order four two pairs joined by a matching form an even cycle.
        assert bool(gap) == (index == 3 or (index == 1 and n >= 5))
        l = int(gap)
        assert np.sum(cube(l).sum(axis=1) == l % 2) == comb(l, l // 2)
        # Two states differing on a cut or its complement agree after
        # adding a potential cancelling the modal difference.
        target = observed[1 + np.argmin(delta)]
        bad = observed[0] != target
        assert np.sum(cube(l) @ (observed[0, bad] - target[bad]) == 2 * (l % 2)) == comb(l, l // 2)


@pytest.mark.parametrize("seed", range(8))
def test_reversible_comparison_and_drift(seed):
    rng = np.random.default_rng(seed)
    n, k = 5, 8
    edges = rng.choice(10, size=k, replace=False)
    y = products(n)[:, edges]
    y = np.vstack([y, -y])
    V = rng.integers(-15, 16, size=len(y))
    classes = np.array_split(rng.permutation(len(y)), 2)
    template = rng.choice([-1, 1], size=k)
    B = cube(k) * template
    weight = integral_weights(4, [3] * k)
    L = rng.choice(k, size=4, replace=False)
    flip = np.arange(2**k)[:, None] ^ (1 << (k - 1 - L))
    rate4 = np.where(B[:, L] == template[L], 1, 3)
    f, r, Y, drift = [], [], [], []
    for group in classes:
        score = B @ y[group].T + V[group]
        value = score.max(axis=1)
        winner = y[group[score.argmax(axis=1)]][:, L]
        increment = value[flip] - value[:, None]
        remainder = increment + 2 * B[:, L] * winner
        assert np.all((0 <= remainder) & (remainder <= 4))
        centered2 = ((2 * B[:, L] - template[L]) * winner).sum(axis=1)
        assert weight @ (rate4 * remainder).sum(axis=1) == 2 * (weight @ centered2)
        base = 2 * B
        base[:, L] = template[L]
        fixed = y[group[(base @ y[group].T + 2 * V[group]).argmax(axis=1)]][:, L]
        ref2 = ((2 * B[:, L] - template[L]) * fixed).sum(axis=1)
        assert np.all(centered2 >= ref2)
        assert weight @ ref2 == 0
        f.append(value)
        r.append(remainder)
        Y.append(winner)
        drift.append((rate4 * increment).sum(axis=1))
    gap = f[0] - f[1]
    dg = gap[flip] - gap[:, None]
    assert np.all(16 * (Y[0] != Y[1]) <= 2 * dg**2 + 8 * (r[0] + r[1]))
    for D in (0, 1, 4, 7):
        clipped = np.clip(gap, -D - 4, D + 4)
        energy = weight @ (rate4 * dg * (clipped[flip] - clipped[:, None])).sum(axis=1)
        assert energy == -2 * (weight @ (clipped * (drift[0] - drift[1])))
        assert energy >= weight @ ((np.abs(gap) <= D) * (rate4 * dg**2).sum(axis=1))


@pytest.mark.parametrize("k", [3, 4, 5, 6])
def test_random_order_covariance_integer_identity(k):
    # Integrate the timestamp exactly by summing all earlier subsets.
    X = cube(k)
    law = integral_weights(4, [1 + j % 3 for j in range(k)])
    W = (X.sum(axis=1) + X[:, 0] * X[:, -1]) ** 2
    y = np.vstack([products(4), -products(4)])[:, :k]
    winner = y[(X @ y.T).argmax(axis=1)]
    m = 2**k
    mask = np.arange(m)
    for g in [winner[:, 0], winner[:, -1], (X @ y.T).max(axis=1)]:
        total = Fraction(0)
        for j in range(k):
            bit = 1 << j
            diff = W[:, None] - W[((mask & ~bit)[:, None] | (mask & bit))]
            for earlier in mask:
                if earlier & bit:
                    continue
                z = (mask & ~earlier)[:, None] | (mask & earlier)
                zp = (z & ~bit) | (mask & bit)
                num = law @ (diff * (g[z] - g[zp])) @ law
                total += Fraction(int(num), 2 * k * comb(k - 1, int(earlier).bit_count()))
        assert total == int(law.sum() * (law @ (g * W)) - (law @ g) * (law @ W))


@pytest.mark.parametrize("seed", range(8))
def test_adaptive_selector_clipping_and_private_coin_cost(seed):
    """Evaluate (6), (8), (9) and (10), integrating override coins per edge."""
    n, p = 5, 1 / 4
    j, k = np.triu_indices(n, 1)
    d = len(j)
    rng = np.random.default_rng(seed)
    H = np.arange(d) == 0
    prob = np.where(H, 1.0, 1 - p)
    law = integral_weights(4, (4 * prob).astype(int)) / 4**d
    B = cube(d)
    b = law @ B
    I = rng.integers(0, n, size=len(B))
    live = (j != np.arange(n)[:, None]) & (k != np.arange(n)[:, None])
    edits = np.where(live[I], rng.random(B.shape), -1.0).argmax(axis=1)
    change = np.zeros_like(B)
    rows = np.arange(len(B))
    change[rows, edits] = -2 * B[rows, edits]
    F = B + change
    assert np.all((np.abs(F) == 1) & (live[I] | (B == F)))
    w = np.bincount(I, weights=law, minlength=n)
    assert w.min() > 0
    avgB = np.stack([law[I == i] @ B[I == i] / w[i] for i in range(n)])
    avgF = np.stack([law[I == i] @ F[I == i] / w[i] for i in range(n)])
    c = np.clip(b + avgF - avgB, -1, 1)
    assert np.all(np.abs(c - avgF) <= np.abs(b - avgB) + 1e-12)
    assert np.all(np.abs(c - b).sum(axis=1) <= 2 + 1e-12)
    sign = np.sign(c - b)
    u = np.divide(c - b, sign - b, out=np.zeros_like(c), where=sign != 0)
    assert np.all((-1e-12 <= u) & (u <= 1 + 1e-12))
    assert np.max(u.sum(axis=1)) <= 1 / p + 1e-12
    assert_allclose((1 - u) * b + u * sign, c, atol=1e-12)
    expectation = 0.0
    cov = 0.0
    for i in range(n):
        coeff = live[i]
        y = np.vstack([products(n - 1), -products(n - 1)])
        survivors = cube(int(coeff.sum()))
        values = (survivors @ y.T).max(axis=1)
        # Conditional distribution of C given all original edges.
        means = ((1 - u[i]) * B + u[i] * sign[i])[:, coeff]
        cond = ((1 + means[:, None] * survivors) / 2).prod(axis=2)
        assert_allclose(cond.sum(axis=1), 1)
        cov += abs((law * ((I == i) - w[i])) @ (cond @ values))
        expectation += w[i] * np.abs(avgF[i, coeff] -
                                     (law * (I == i)) @ means / w[i]).sum()
    a = change_rate = variation = 0.0
    for h in range(d):
        other = rows ^ (1 << (d - 1 - h))
        prob_change = np.where(B[:, h] == 1, 1 - prob[h], prob[h])
        mass = law * prob_change
        same = I == I[other]
        change_rate += mass @ (~same)
        a += 0.5 * mass @ (same * np.abs(change - change[other]).sum(axis=1))
        # Absolute W for each outcome of its own override, masked by I.
        for i, e in product(range(n), range(d)):
            if not live[i, e]:
                continue
            zero = (I == i) * change[:, e]
            one = (I == i) * (F[:, e] - sign[i, e])
            outcomes = [(1 - u[i, e], zero), (u[i, e], one)]
            for p0, r0 in outcomes:
                for p1, r1 in outcomes:
                    if h != e and r0 is not r1:
                        continue
                    for idx, redraw in [(rows, 1 - prob_change), (other, prob_change)]:
                        coeff = p0 * (p1 if h == e else 1)
                        variation += coeff * (law * redraw) @ np.abs(r0 - r1[idx])
    assert cov <= 2 * change_rate + 1e-12
    assert expectation <= 4 * change_rate + 1e-12
    assert variation <= 2 * a + (4 + 4 / p) * change_rate + 4 / p + 1e-12


@pytest.mark.parametrize("n", range(4, 9))
@pytest.mark.parametrize("T", [0.9, 3.2])
def test_shared_action_density(n, T):
    rng = np.random.default_rng(241 + n)
    x = cube(n + 1)
    s, x = x[:, :1], x[:, 1:]
    C = np.triu(rng.choice([-1, 1], size=(n, n)), k=1)
    C = C + C.T
    h = s * x * (x @ C) / T
    w = np.exp(h.sum(axis=1) / 2)
    P = w / w.sum()
    W = np.exp(-h)
    q = P @ W
    assert_allclose(q, P @ (1 / np.cosh(h)))
    cross = W.T @ (P[:, None] * W)
    assert_allclose(np.diag(cross), 1)
    V = q @ q / n
    next_v = []
    mixture = np.zeros((len(w), len(w)))
    for i in range(n):
        D = C.copy()
        D[i, :] = D[:, i] = 0
        d = s * x * (x @ D) / T
        w2 = np.exp(d.sum(axis=1) / 2)
        assert_allclose(w2.sum() / w.sum(), q[i])
        new_q = w2 @ np.exp(-d) / w2.sum()
        other = np.arange(n) != i
        assert_allclose(cross[i, other], q[i] * new_q[other] * np.cosh(C[i, other] / T))
        next_v.append(np.mean(new_q[other] ** 2))
        mixture += q[i] ** 2 / (n * V) * np.outer(w2, w2) / w2.sum() ** 2
    G = W @ W.T / n
    assert_allclose(G * np.outer(P, P) / V, mixture, atol=1e-13)
    var = P @ ((G - V) ** 2) @ P
    gram = cross - np.outer(q, q)
    assert_allclose(var, 2 * (P @ (W @ q / n - V) ** 2) + (gram**2).mean(), atol=1e-12)
    assert_allclose(var + V**2, 1 / n + (1 - 1 / n) * np.cosh(1 / T)**2
                    * (q**2 @ np.array(next_v)) / n)
    assert_allclose(P @ G @ P, V)


@pytest.mark.parametrize("seed", range(8))
def test_partial_weakening_and_pins(seed):
    n, T = 6, 1.45
    x = cube(n + 1)
    s, x = x[:, :1], x[:, 1:]
    rng = np.random.default_rng(seed)
    C = np.triu(rng.choice([-1, 1], size=(n, n)), 1)
    C = (C + C.T).astype(float)
    C[-2, :] *= 0.25
    C[:, -2] *= 0.25
    C[-1, :] = C[:, -1] = 0
    prior = (1 + x[:, -2] / 2) * (1 + s[:, 0] / 2)
    active = range(n - 2)

    def weights(D):
        return prior * np.exp((s * x * (x @ D)).sum(axis=1) / (2 * T))

    def factors(D, i):
        h = s[:, 0] * x[:, i] * (x @ D[:, i]) / T
        return np.stack([np.exp(-h), np.exp(-h / 3), 1 + x[:, i] / 2, 1 + s[:, 0] / 2])

    P = weights(C)
    P = P / P.sum()
    for i in active:
        for a, W in enumerate(factors(C, i)):
            assert P @ W**2 <= 9 / 4 + 1e-13
            D = C.copy()
            if a < 2:
                D[i] *= (0, 2 / 3)[a]
                D[:, i] *= (0, 2 / 3)[a]
                assert_allclose(P * W / (P @ W), weights(D) / weights(D).sum())
            for j in active:
                if j == i:
                    continue
                before = factors(C, j) @ (P * W)
                after = factors(D, j) @ (P * W)
                assert np.all(np.abs(np.log(before / after)) <= 1 / T + 1e-13)
