"""Small finite identities for conditional repairs, row decoders and fourth moments.

All probabilities are summed over the displayed finite spaces. No sampling of
the tilted laws, large-n error rates or minimax convergence is assumed.
"""

from fractions import Fraction
from itertools import combinations, product
from math import prod

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.special import logsumexp, xlogy


def cube(n):
    return np.array(list(product((-1, 1), repeat=n)), dtype=np.int64)


def kl(p, q):
    return (xlogy(p, p) - xlogy(p, q)).sum(axis=-1)


def ising(n, T):
    # Column order is by the larger endpoint. The last n-1 signs form the new row.
    edges = [(j, k) for k in range(1, n) for j in range(k)]
    B = cube(len(edges))
    x = cube(n + 1)
    Y = np.column_stack([x[:, 0] * x[:, j + 1] * x[:, k + 1] for j, k in edges])
    raw = (B @ Y.T) / T
    L = logsumexp(raw, axis=1, keepdims=True)
    return B, T * (L[:, 0] - np.log(len(x))), np.exp(raw - L), Y


def pressure(W, S):
    a = logsumexp(-W / S)
    return -S * (a - np.log(W.size)), np.exp(-W / S - a)


@pytest.mark.parametrize("n", [4, 5])
@pytest.mark.parametrize("T,S", [(0.6, 1.0), (2.0, 0.35), (1.1, 0.19)])
def test_terminal_and_column_identities(n, T, S):
    rng = np.random.default_rng(n)
    A, WA, mu, Y = ising(n, T)
    B, WB, nu, _ = ising(n - 1, T)
    V, P = pressure(WA, S)
    U, Pk = pressure(WB, S)
    delta = V - U
    m = len(B)
    d = len(A) // m
    R = P.reshape(m, d).sum(axis=1)
    cond = P.reshape(m, d) / R[:, None]
    assert_allclose(P.reshape(m, d).sum(axis=0), 1 / d)
    C = -S * (logsumexp(-WA.reshape(m, d) / S, axis=1) - np.log(d)) - WB
    assert_allclose(np.log(cond * d) * S + WA.reshape(m, d) - WB[:, None],
                    np.broadcast_to(C[:, None], (m, d)), atol=1e-12)
    # Reference from the row. Each (row, label) acts by a permutation.
    g = rng.random((m, d))
    g /= g.sum(axis=1, keepdims=True)
    pi = rng.random((d, 4))
    pi /= pi.sum(axis=1, keepdims=True)
    target = np.stack([rng.permutation(m) for _ in range(d * 4)]).reshape(d, 4, m)
    z = ((WA.reshape(m, d).T[:, None, :] - WB[target] - delta) / S
         + np.log(g[target, np.arange(d)[:, None, None]] * d))
    assert_allclose((P.reshape(m, d).T[:, None, :] * pi[:, :, None] * np.exp(z)).sum(), 1)
    logg = np.log(pi[:, :, None]) + z
    prob = np.exp(logg - logsumexp(logg, axis=1, keepdims=True))
    var = (prob * z).sum(axis=1) - kl(prob.transpose(0, 2, 1), pi[:, None, :])
    assert_allclose(var, logsumexp(logg, axis=1), atol=1e-13)
    # Both the ultimately chosen and reference kernels can use all signs.
    K = rng.random((m, d, m)) + 0.1
    K[:, :, -1] = 0
    K /= K.sum(axis=2, keepdims=True)
    Kbar = (K * cond[:, :, None]).sum(axis=1)
    h = Kbar.sum(axis=0)
    assert h[-1] == 0
    K, Kbar, h = K[:, :, :-1], Kbar[:, :-1], h[:-1]
    ratio = Pk[None, :-1] / (Pk[:, None] * h)
    Q = Kbar @ (Pk[:-1] / h)
    assert_allclose(Q.sum(), Pk[:-1].sum())
    L = S * np.log((Kbar * ratio).sum(axis=1))
    cost = np.exp((C[:, None] + WB[:, None] - WB[None, :-1] - delta) / S) / h
    assert_allclose(R @ (Kbar * cost).sum(axis=1), 1 - Pk[-1])
    assert_allclose(delta - R @ (C + L), S * kl(R, Q), atol=1e-12)
    omega = K * ratio[:, None, :]
    omega /= omega.sum(axis=2, keepdims=True)
    omegabar = (omega * cond[:, :, None]).sum(axis=1)
    assert np.all(kl(omegabar, Kbar) <= (cond * kl(omega, K)).sum(axis=1) + 1e-13)
    assert np.all(S * (cond * np.log((K * ratio[:, None, :]).sum(axis=2))).sum(axis=1)
                  <= L + 1e-13)
    # The last spin is in the fastest position in the enumerated spin law.
    extended = np.repeat(np.repeat(nu, 2, axis=1) / 2, d, axis=0)
    Jx = P @ kl(mu, extended)
    Ja = R @ kl(cond, 1 / d)
    E = P @ (mu * (A @ Y.T)).sum(axis=1)
    Dx = P @ kl(mu, 1 / mu.shape[1])
    De = kl(P, 1 / len(P))
    assert_allclose(Ja, De - kl(R, 1 / m), atol=1e-12)
    assert Ja >= 2 * De / n - 1e-12
    assert Jx >= (Dx - np.log(2)) / n - 1e-12
    assert_allclose(R @ C, 2 * E / n - T * Jx + S * Ja, atol=1e-12)
    # Substitute the stationary expression explicitly. No claim these trial
    # temperatures optimize, or that a small board is in the interior.
    M = E - 2 * T * Dx / 3 + 4 * S * De / 3
    assert_allclose(delta - 1.5 * M / n, E / (2 * n) - T * (Jx - Dx / n)
                    + S * (Ja - 2 * De / n) + R @ L + S * kl(R, Q), atol=1e-12)


@pytest.mark.parametrize("n,t", [(4, 1), (5, 1), (5, 2)])
@pytest.mark.parametrize("T,S", [(0.7, 0.3), (2.3, 0.4)])
def test_adaptive_observation_and_two_completion_prices(n, t, T, S):
    A, WA, _, _ = ising(n, T)
    B, WB, _, _ = ising(n - t, T)
    V, P = pressure(WA, S)
    U, Pk = pressure(WB, S)
    R = P.reshape(len(B), -1).sum(axis=1)
    d = len(A) // len(B)
    C = -S * (logsumexp(-WA.reshape(len(B), d) / S, axis=1) - np.log(d)) - WB
    max_ratio = np.ones(len(B))
    first = np.zeros(len(B))

    def visit(ids, active, stopped):
        row = (np.arange(d) + d * ids[:, None]).ravel()
        H = pressure(WA[row], S)[0] - pressure(WB[ids], S)[0]
        r = R[ids] / R[ids].sum()
        p = Pk[ids] / Pk[ids].sum()
        ratio = Pk[ids].sum() / R[ids].sum()
        assert_allclose((H - V + U) / S, np.log(ratio), atol=1e-12)
        assert_allclose(H, S * logsumexp(C[ids] / S, b=r), atol=1e-12)
        assert_allclose(H - r @ C[ids], S * kl(r, p), atol=1e-12)
        max_ratio[ids] = np.maximum(max_ratio[ids], ratio)
        if not stopped and (not active or ratio >= 1.01 or len(active) == 1):
            first[ids] = ratio
            stopped = True
        if active:
            # The index depends only on answers fixed throughout this cell.
            bit = active[0] if len(ids) == len(B) or B[ids[0], 0] < 0 else active[-1]
            rest = tuple(a for a in active if a != bit)
            for v in (-1, 1):
                visit(ids[B[ids, bit] == v], rest, stopped)

    visit(np.arange(len(B)), tuple(range(B.shape[1])), False)
    assert_allclose(R @ first, 1)
    for level in np.unique(max_ratio):
        assert R[max_ratio >= level].sum() * level <= 1 + 1e-12


def subsets(group):
    for k in range(len(group) + 1):
        for J in combinations(group, k):
            yield frozenset(J)


def inclusion_polynomial(weights):
    result = {}
    for J in subsets(weights):
        if sum(len(p) for p in J) > len(frozenset().union(*J)):
            continue
        term = prod((weights[p] for p in J), start=Fraction(1))
        for I in subsets(J):
            result[I] = result.get(I, 0) + (-1) ** (len(J) - len(I)) * term
    assert sum(result.values()) == 1 and min(result.values()) >= 0
    return result


def thin(law, keep):
    result = {}
    for J, probability in law.items():
        for I in subsets(J):
            mass = probability * prod(keep[p] if p in I else 1 - keep[p] for p in J)
            result[I] = result.get(I, 0) + mass
    return result


@pytest.mark.parametrize("n", [3, 4, 5])
@pytest.mark.parametrize("kappa", [2, 3])
def test_joint_thinning_and_conjugates(n, kappa):
    groups = [frozenset(p) for l in [1, 2] for p in combinations(range(n), l)]
    b = {p: Fraction(1, 4 * n * kappa) for p in groups}
    cap = {p: kappa * b[p] for p in groups}
    r = {p: b[p] * Fraction(i % 3 + 1, 4) for i, p in enumerate(groups)}
    z = {p: b[p] * Fraction(i % 5, 4) for i, p in enumerate(groups)}
    laws = [inclusion_polynomial(w) for w in (cap, r, z)]
    for w, law in zip([r, z], laws[1:]):
        assert thin(laws[0], {p: w[p] / cap[p] for p in groups}) == law
    a, c = [np.array([float(law[I]) for I in laws[0]]) for law in laws[1:]]
    R, Z, B = [np.array(list(w.values()), dtype=float) for w in (r, z, b)]
    loss = kl(Z, R) + (R - Z).sum()
    joint = kl(Z, R) + kl(kappa * B - Z, kappa * B - R)
    assert kl(c, a) <= joint + 1e-12
    assert joint <= kappa / (kappa - 1) * loss + 1e-12
    x = np.linspace(-3, 4, len(B))
    ratio = R / B
    optimum = R * np.exp(x) / (1 - ratio + ratio * np.exp(x))
    entropy = kl(optimum, R) + kl(B - optimum, B - R)
    assert_allclose(optimum @ x - entropy, B @ np.log1p(ratio * np.expm1(x)))


def matrixes(n, boards=None):
    edges = np.triu_indices(n, 1)
    if boards is None:
        boards = cube(len(edges[0]))
    A = np.zeros((len(boards), n, n), dtype=int)
    A[:, edges[0], edges[1]] = boards
    return A + A.transpose(0, 2, 1)


def trace4(A):
    return ((A @ A) ** 2).sum(axis=(-1, -2))


def falling(n, k):
    return prod(range(n - k + 1, n + 1))


def deficit(A):
    j = A.shape[-1]
    return j * (j - 1) * (2 * j - 3) - trace4(A)


@pytest.mark.parametrize("n", range(4, 7))
def test_all_fourth_moment_and_chain_identities(n):
    A = matrixes(n)
    D = deficit(A)
    assert D.sum() == 0
    assert (D**2).sum() == len(A) * 8 * falling(n, 4)
    by_delta, count = np.unique(D, return_counts=True)
    cols = np.arange(n)
    G = A @ A
    row_q = np.zeros(len(A), dtype=int)
    for i in range(n):
        j = cols != i
        B, a = A[:, j][:, :, j], A[:, i, j]
        Ba = (B @ a[:, :, None])[:, :, 0]
        assert np.array_equal(Ba, G[:, j, i])
        assert np.array_equal(trace4(A), trace4(B) + 4 * (Ba**2).sum(axis=1) + 2 * (n - 1)**2)
        row_q += (Ba**2).sum(axis=1) - (n - 1) * (n - 2)
    assert np.array_equal(row_q, -D)
    for j in range(2, n + 1):
        B = A[:, :j - 1, :j - 1]
        y = A[:, j - 1, :j - 1]
        N = B @ B - (j - 2) * np.eye(j - 1, dtype=int)
        q = np.einsum("ij,ijk,ik->i", y, N, y)
        R = (N**2).sum(axis=(1, 2))
        D_j = deficit(A[:, :j, :j])
        assert np.array_equal(D_j - deficit(B), -4 * q)
        assert np.array_equal(R, falling(j - 1, 3) - deficit(B))
        for d, num in zip(by_delta, count):
            # The exact two means used by (5), including all nonempty shells.
            assert D_j[D == d].sum() * falling(n, 4) == d * num * falling(j, 4)
            if j >= 4:
                assert -q[D == d].sum() * falling(n, 4) == falling(j - 1, 3) * num * d
                assert (R[D == d].sum() * falling(n, 4)
                        == falling(j - 1, 3) * num * (falling(n, 4) - (j - 4) * d))


@pytest.mark.parametrize("m", range(3, 7))
@pytest.mark.parametrize("lam", [0.001, 0.09, 0.43])
def test_row_moment_upper_bound_and_tilts(m, lam):
    n = m + 1
    y = cube(m)
    boards = matrixes(m)
    for B in np.array_split(boards, min(len(boards), 16)):
        N = (B @ B - (m - 1) * np.eye(m)) / n
        R = (N**2).sum(axis=(1, 2))
        q = np.einsum("ij,bjk,ik->bi", y, N, y)
        assert_allclose(q.mean(axis=1), 0, atol=1e-13)
        assert_allclose((q**2).mean(axis=1), 2 * R, atol=1e-13)
        L = logsumexp(-lam * q, axis=1) - np.log(len(y))
        h = (m - 1) / n
        assert np.all(L <= lam**2 * R / (1 - 2 * lam * h) + 1e-12)
        prob = np.exp(-lam * q - L[:, None]) / len(y)
        mean = (prob * q).sum(axis=1)
        assert np.all(mean <= 1e-12)
        assert_allclose(kl(prob, 1 / len(y)), -lam * mean - L, atol=1e-12)
        if lam == 0.001:
            assert np.max(np.abs(2 * lam * np.linalg.eigvalsh(N))) < 1 / 8
            assert np.all((prob * (q - mean[:, None])**2).sum(axis=1) <= 16 * R + 1e-12)


@pytest.mark.parametrize("n", [4, 5, 6])
@pytest.mark.parametrize("z", [0.3 + 1j, 1.6 + 0.25j])
def test_resolvent_decoder_and_edited_star(n, z):
    m = n - 1
    B = matrixes(m)
    eye = np.eye(m)
    y = cube(m)
    R = np.linalg.inv(z * eye - B / np.sqrt(n))
    K = 1 / z.imag
    lam = 0.1 / K
    q = np.einsum("ij,bjk,ik->bi", y, R, y)
    g = np.trace(R, axis1=1, axis2=2)[:, None]
    vals = np.stack([(q - g).real, (q - g).imag, (g - q).real, (g - q).imag], axis=2)
    assert np.all(vals.max(axis=2) >= np.abs(q - g) / np.sqrt(2) - 1e-13)
    L = logsumexp(lam * vals, axis=1) - np.log(len(y))
    assert np.all(L <= 2 * lam**2 * K**2 * n + 1e-12)
    log_decode = logsumexp(lam * vals - L[:, None, :], axis=2) - np.log(4)
    assert_allclose(np.exp(log_decode).mean(axis=1), 1)
    assert np.all(log_decode >= lam * vals.max(axis=2) - 2 * lam**2 * K**2 * n - np.log(4) - 1e-12)
    # Reverse two edges sharing an endpoint, so M = 2.
    D = B.copy()
    D[:, 0, 1:3] *= -1
    D[:, 1:3, 0] *= -1
    diff = np.linalg.inv(z * eye - D / np.sqrt(n)) - R
    delta = np.einsum("ij,bjk,ik->bi", y, diff, y) - np.trace(diff, axis1=1, axis2=2)[:, None]
    assert np.max(np.abs(delta)) <= 8 * K**2 * np.sqrt(n)
    for index, row in enumerate(y):
        A = np.zeros((len(B), n, n), dtype=int)
        A[:, :m, :m] = B
        A[:, m, :m] = A[:, :m, m] = row
        G = np.linalg.inv(z * np.eye(n) - A / np.sqrt(n))
        assert_allclose(G[:, m, m], 1 / (z - q[:, index] / n), atol=1e-12)


@pytest.mark.parametrize("n", [4, 5, 6])
@pytest.mark.parametrize("lam", [0.001, 0.03])
def test_sequential_reweighting_stop_and_entropy(n, lam):
    A = matrixes(n)
    for threshold in (24 * np.sqrt(n), 2.8):
        likelihood = np.ones(len(A))
        entropy = np.zeros(len(A))
        alive = np.ones(len(A), dtype=bool)
        for j in range(2, n + 1):
            B = A[:, :j - 1, :j - 1]
            alive &= np.max(np.abs(np.linalg.eigvalsh(B)), axis=1) <= threshold
            N = (B @ B - (j - 2) * np.eye(j - 1)) / n
            y = cube(j - 1)
            q = np.einsum("ij,bjk,ik->bi", y, N, y)
            L = logsumexp(-lam * q, axis=1) - np.log(len(y))
            log_rate = -lam * q - L[:, None]
            bits = A[:, j - 1, :j - 1] > 0
            ids = bits @ (2**np.arange(j - 2, -1, -1))
            likelihood *= np.exp(log_rate[np.arange(len(A)), ids] * alive)
            entropy += (log_rate * np.exp(log_rate)).mean(axis=1) * alive
        assert_allclose(likelihood.mean(), 1, atol=1e-12)
        assert_allclose(likelihood @ np.log(likelihood), likelihood @ entropy, atol=1e-9)
        assert likelihood @ deficit(A) >= -1e-12
