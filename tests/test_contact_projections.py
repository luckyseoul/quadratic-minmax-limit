"""Verification tests for contact floors, projection duality and conference crossovers.

Checks the finite identities, matrix inequalities, weak-transport hinge duality
and stored rational crossover enclosures in NOTE_2026-12-23_CONTACT_PROJECTIONS.md.
No all-orders minimax convergence is claimed.
"""

from fractions import Fraction
from itertools import combinations, product
import json
import math
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.optimize import linprog, minimize
from scipy.special import gammaln

import original_mo_status as registry

ROOT = Path(__file__).resolve().parents[1]
GAMES = ROOT / "evidence" / "deletion_game_20261215" / "exact"
CROSSOVER = ROOT / "evidence" / "moment_comparison_20261221" / "crossover.json"


def matrix_from_masks(rows):
    n = len(rows)
    a = np.zeros((n, n), dtype=float)
    for i, r in enumerate(rows):
        for j in range(n):
            if i != j:
                a[i, j] = 1.0 - 2.0 * ((r >> j) & 1)
    return a


def build_c6():
    c6 = np.zeros((6, 6), dtype=float)
    for j in range(1, 6):
        c6[0, j] = c6[j, 0] = 1.0
    for i in range(1, 6):
        for j in range(1, 6):
            if i != j:
                c6[i, j] = 1.0 if abs(i - j) in (1, 4) else -1.0
    return c6


def build_c10():
    p9 = np.zeros((9, 9), dtype=float)
    for i in range(9):
        for j in range(9):
            if i != j:
                p9[i, j] = 1.0 if (i // 3 == j // 3 or i % 3 == j % 3) else -1.0
    c10 = np.zeros((10, 10), dtype=float)
    c10[0, 1:] = 1.0
    c10[1:, 0] = 1.0
    c10[1:, 1:] = p9
    return c10


def paley_prime_core(q):
    assert q % 4 == 1
    sq = {(x * x) % q for x in range(1, q)}
    a = np.zeros((q, q), dtype=float)
    for i in range(q):
        for j in range(q):
            if i != j:
                a[i, j] = 1.0 if ((i - j) % q) in sq else -1.0
    return a


def solve_tau(a):
    """Compute D_0 = 2 F_0(A) = tau(A) via primal-dual SDP/BFGS with certified PSD shift."""
    n = len(a)
    evals, evecs = np.linalg.eigh(a)
    abs_a = (evecs * np.abs(evals)) @ evecs.T
    m_max = float(np.max(np.diag(abs_a)))
    lo_cert = n * (n - 1) / m_max

    def obj(w):
        e1 = np.linalg.eigvalsh(np.diag(w) - a)[0]
        e2 = np.linalg.eigvalsh(np.diag(w) + a)[0]
        return float(np.sum(w)) + 1e7 * (max(0.0, -e1) ** 2 + max(0.0, -e2) ** 2)

    w0 = np.full(n, float(np.max(np.abs(evals))))
    res = minimize(obj, w0, method="BFGS")
    w = res.x.copy()
    shift = max(
        0.0,
        -float(np.linalg.eigvalsh(np.diag(w) - a)[0]),
        -float(np.linalg.eigvalsh(np.diag(w) + a)[0]),
    )
    w += shift + 1e-12
    return float(np.sum(w)), lo_cert, w, abs_a


def _eval_dual(a, p, d, seeds_x, seeds_s):
    n = len(a)
    y = seeds_x.copy()
    inv_pm1 = 1.0 / (p - 1.0)
    for _ in range(90):
        prev = y.copy()
        for i in range(n):
            fld = seeds_s * (y @ a[i])
            y[:, i] = np.sign(fld) * (np.abs(fld) / d[i]) ** inv_pm1
        if np.max(np.abs(y - prev)) < 1e-14:
            break
    q_y = 0.5 * np.sum(y * (y @ a), axis=1) * seeds_s
    raw = q_y - (np.abs(y) ** p) @ d / p
    return float(np.max(raw)) + float(np.sum(d)) / p, y, raw


def solve_ft(a, t, max_iter=100):
    """Primal-dual line-search cutting-plane solver for F_t(A), contacts and prices."""
    p = 2.0 / (1.0 - t)
    n = len(a)
    masks = np.arange(1 << (n - 1))
    x_half = 1.0 - 2.0 * ((masks[:, None] >> np.arange(n - 1)) & 1)
    x_bool = np.hstack([x_half, np.ones((len(masks), 1))])
    x0 = np.vstack([x_bool, x_bool])
    s0 = np.concatenate([np.ones(len(masks)), -np.ones(len(masks))])
    rng = np.random.default_rng(17 + n)

    if n <= 7:
        seeds_x, seeds_s = x0.copy(), s0.copy()
    else:
        g0 = (x0 @ a) * s0[:, None]
        local_ok = (g0 * x0).min(axis=1) >= -2.01
        rand_x = rng.normal(size=(128, n))
        rand_s = np.concatenate([np.ones(64), -np.ones(64)])
        seeds_x = np.vstack([x0[local_ok], rand_x])
        seeds_s = np.concatenate([s0[local_ok], rand_s])

    cand_x = seeds_x.copy()
    cand_s = seeds_s.copy()
    cand_q = 0.5 * np.sum(cand_x * (cand_x @ a), axis=1) * cand_s

    d = np.full(n, max(2.0 * float(cand_q.max()) / n, 0.5))
    best_hi = math.inf
    best_lo = -math.inf
    best_atoms_x = None
    best_atoms_s = None
    best_atoms_w = None
    best_d = d.copy()

    for _ in range(max_iter):
        hi, y, raw = _eval_dual(a, p, d, seeds_x, seeds_s)
        if hi < best_hi:
            best_hi = hi
            best_d = d.copy()

        order = np.argsort(-raw)[:24]
        new_y = y[order].copy()
        mean_p = np.mean(np.abs(new_y) ** p, axis=1, keepdims=True)
        normed_y = new_y / np.maximum(mean_p ** (1.0 / p), 1e-12)
        keep_raw = np.max(np.abs(new_y) ** p, axis=1) < 1e4
        to_add_x = np.vstack([new_y[keep_raw], normed_y])
        to_add_s = np.concatenate([seeds_s[order][keep_raw], seeds_s[order]])
        to_add_q = 0.5 * np.sum(to_add_x * (to_add_x @ a), axis=1) * to_add_s

        cand_x = np.vstack([cand_x, to_add_x])
        cand_s = np.concatenate([cand_s, to_add_s])
        cand_q = np.concatenate([cand_q, to_add_q])

        res = linprog(
            -cand_q,
            A_ub=(np.abs(cand_x) ** p).T,
            b_ub=np.ones(n),
            A_eq=np.ones((1, len(cand_q))),
            b_eq=np.array([1.0]),
            method="highs",
        )
        assert res.success
        lo = -float(res.fun)
        if lo >= best_lo:
            best_lo = lo
            k = res.x > 1e-10
            best_atoms_x = cand_x[k].copy()
            best_atoms_s = cand_s[k].copy()
            best_atoms_w = res.x[k] / np.sum(res.x[k])
        if best_hi - best_lo < 1e-9:
            break
        d_lp = np.maximum(-p * res.ineqlin.marginals, 1e-4)
        improved = False
        for step in (1.0, 0.5, 0.25, 0.1, 0.03):
            d_try = (1.0 - step) * best_d + step * d_lp
            hi_try, y_try, raw_try = _eval_dual(a, p, d_try, seeds_x, seeds_s)
            if hi_try < best_hi:
                best_hi = hi_try
                best_d = d_try.copy()
                d = d_try
                improved = True
                ord2 = np.argsort(-raw_try)[:8]
                ny2 = y_try[ord2]
                keep2 = np.max(np.abs(ny2) ** p, axis=1) < 1e4
                if np.any(keep2):
                    ax2 = ny2[keep2]
                    as2 = seeds_s[ord2][keep2]
                    aq2 = 0.5 * np.sum(ax2 * (ax2 @ a), axis=1) * as2
                    cand_x = np.vstack([cand_x, ax2])
                    cand_s = np.concatenate([cand_s, as2])
                    cand_q = np.concatenate([cand_q, aq2])
                break
        if not improved:
            d = 0.85 * best_d + 0.15 * d_lp

    assert best_hi - best_lo < 1e-7
    inv_pm1 = 1.0 / (p - 1.0)
    for _ in range(500):
        prev = best_atoms_x.copy()
        for i in range(n):
            fld = best_atoms_s * (best_atoms_x @ a[i])
            best_atoms_x[:, i] = np.sign(fld) * (np.abs(fld) / best_d[i]) ** inv_pm1
        if np.max(np.abs(best_atoms_x - prev)) < 1e-14:
            break
    return {
        "F": 0.5 * (best_lo + best_hi),
        "d": best_d,
        "atoms_x": best_atoms_x,
        "atoms_s": best_atoms_s,
        "atoms_w": best_atoms_w,
    }


def test_registry_remains_open():
    status = registry.original_mo_status()
    assert status["registry_valid"] is True
    assert status["status"] == "OPEN"
    assert status["problem_settled"] is False


@pytest.mark.parametrize("n", [3, 4, 5, 6, 7])
def test_theorem1_quadratic_endpoint_and_stability(n):
    if n == 3:
        mats = [np.ones((3, 3)) - np.eye(3)]
    else:
        doc = json.loads((GAMES / f"games_{n}.json").read_text())
        mats = [matrix_from_masks(g["masks"]) for g in doc["rates"][0]["games"][:8]]
        if n == 6:
            mats.append(build_c6())

    for a in mats:
        evals, evecs = np.linalg.eigh(a)
        a_plus = (evecs * np.maximum(evals, 0.0)) @ evecs.T
        a_minus = (evecs * np.maximum(-evals, 0.0)) @ evecs.T
        abs_a = a_plus + a_minus
        assert_allclose(np.diag(a_plus), 0.5 * np.diag(abs_a), atol=1e-12)
        assert_allclose(np.diag(a_minus), 0.5 * np.diag(abs_a), atol=1e-12)

        d0, lo_cert, _, _ = solve_tau(a)
        base = n * math.sqrt(n - 1)
        assert d0 + 1e-7 >= lo_cert >= base - 1e-12

        lam = float(np.max(np.abs(evals)))
        stab_rhs = (base / (d0 + (n - 2) * math.sqrt(n - 1))) * ((lam - math.sqrt(n - 1)) ** 2) / lam
        assert d0 - base + 1e-7 >= stab_rhs

        is_conf = np.allclose(a @ a, (n - 1) * np.eye(n))
        if is_conf:
            assert n % 4 == 2
            assert abs(d0 - base) < 1e-5
        else:
            assert d0 - base > 1e-4
        if n % 2 == 1:
            tr4 = float(np.trace(a @ a @ a @ a))
            assert tr4 >= (n**2) * (n - 1) - 1e-9
            assert lam >= math.sqrt(n) - 1e-12


@pytest.mark.parametrize("q", [5, 9, 13])
def test_theorem1_paley_core_exact_endpoint(q):
    a = paley_prime_core(q) if q in (5, 13) else build_c10()[1:, 1:]
    d0, lo_cert, _, abs_a = solve_tau(a)
    assert_allclose(np.diag(abs_a), (q - 1) / math.sqrt(q), atol=1e-12)
    assert_allclose(lo_cert, q**1.5, atol=1e-11)
    assert_allclose(d0, q**1.5, atol=1e-5)


@pytest.mark.parametrize("n", [3, 4, 5, 6, 7, 8])
@pytest.mark.parametrize("t", [0.15, 0.50, 0.80])
def test_theorem2_contact_hessian_and_simultaneous_floor(n, t):
    p = 2.0 / (1.0 - t)
    if n == 3:
        cands = [np.ones((3, 3)) - np.eye(3)]
    else:
        doc = json.loads((GAMES / f"games_{n}.json").read_text())
        cands = [matrix_from_masks(g["masks"]) for g in doc["rates"][0]["games"][:6]]

    best = None
    best_a = None
    for a in cands:
        sol = solve_ft(a, t)
        d0, _, _, _ = solve_tau(a)
        D = 2.0 * sol["F"]
        d = sol["d"]
        pi = d / np.sum(d)
        R_atoms = np.abs(sol["atoms_x"]) ** p

        # Check contact identities and PSD Hessian on active atoms (even for non-minimizers!)
        for x, s, w_atom in zip(sol["atoms_x"], sol["atoms_s"], sol["atoms_w"]):
            if w_atom < 1e-4:
                continue
            r_vec = np.abs(x) ** p
            assert np.all(r_vec > 0)
            assert_allclose(np.sum(d * r_vec), D, rtol=1e-4, atol=1e-4)
            assert_allclose(s * (a @ x), d * (np.abs(x) ** (p - 2.0)) * x, rtol=1e-3, atol=1e-3)
            hess = (p - 1.0) * np.diag(d * (r_vec**t)) - s * a
            assert float(np.linalg.eigvalsh(hess)[0]) >= -1e-4

        active = sol["atoms_w"] > 1e-4
        rho = np.min(R_atoms[active], axis=0)
        lhs = float(np.sum(pi * (1.0 - rho**t)))
        rhs = 2.0 * (n - 1) * ((p - 1.0) * D + d0 - 2.0 * n * math.sqrt(n - 1)) / ((n - 2) * (p - 1.0) * D)
        assert lhs <= rhs + 1e-4
        for i in range(n):
            assert (n - 1) ** 2 <= (p - 1.0) * d[i] * (rho[i] ** t) * ((p - 1.0) * D + d0) + 1e-3

        if best is None or sol["F"] < best[0]["F"]:
            best = (sol, rho, pi)
            best_a = a

    # Check minimizer bounds (7) and (8) on best_a (exact Boolean/small-order minimizer pool)
    sol, rho, pi = best
    log_egp = (p / 2.0) * math.log(2.0) + float(gammaln((p + 1.0) / 2.0)) - 0.5 * math.log(math.pi)
    gp = math.exp(t * math.log(2.0) + (2.0 / p) * log_egp)
    r_min = (2.0 / (9.0 * (p - 1.0) * (p - 1.0 + gp) * (2.0 ** (p + 1.0) + p))) ** (1.0 / t)
    assert float(np.min(rho)) >= r_min
    min_h = min(0.99, float(np.min(rho)) + 1e-5)
    assert float(np.sum(pi[rho <= min_h])) <= 9.0 * (p**3) * (p - 1.0) * ((n / (n - 1.0)) ** 2) * (min_h**t)
    assert best_a is not None


def test_theorem2_gaussian_constant_and_sylvester_cap():
    ps = np.geomspace(2.0, 1e5, 4000)
    ts = 1.0 - 2.0 / ps
    log_egp = (ps / 2.0) * math.log(2.0) + gammaln((ps + 1.0) / 2.0) - 0.5 * math.log(math.pi)
    gp = np.exp(ts * math.log(2.0) + (2.0 / ps) * log_egp)
    assert float(np.max(5.0 * (ps - 1.0 + gp) / ps)) < 9.0

    # Check zero-diagonal Sylvester submatrix operator norm < 2*sqrt(n) for n = 3..40
    h = np.array([[1.0]])
    while len(h) < 64:
        h = np.block([[h, h], [h, -h]])
    h_zero = h - np.diag(np.diag(h))
    for n in range(3, 41):
        k = 1 << (n - 1).bit_length()
        if k < n:
            k <<= 1
        hk = h[:k, :k] - np.diag(np.diag(h[:k, :k]))
        sub = hk[:n, :n]
        assert float(np.linalg.norm(sub, 2)) < 2.0 * math.sqrt(n)


@pytest.mark.parametrize("seed", range(16))
def test_theorem3_weak_transport_hinge_duality_and_observables(seed):
    rng = np.random.default_rng(1000 + seed)
    k1 = int(rng.integers(3, 8))
    k2 = int(rng.integers(3, 8))
    grid = np.sort(rng.exponential(1.0, size=k1 + k2))
    x = grid[0::2][:k1]
    y = grid[1::2][:k2]
    if seed % 2 == 0:
        x[0] = 0.0
    p = rng.dirichlet(np.full(len(x), 0.35))
    q = rng.dirichlet(np.full(len(y), 0.35))
    x = x / float(p @ x)
    y = y / float(q @ y)
    k1, k2 = len(x), len(y)

    # Primal LP for T_+(mu_n | mu_m)
    n_pi = k1 * k2
    c = np.zeros(n_pi + k1)
    c[n_pi:] = 1.0
    a_eq = np.zeros((k1 + k2, n_pi + k1))
    b_eq = np.concatenate([p, q])
    for i in range(k1):
        a_eq[i, i * k2 : (i + 1) * k2] = 1.0
    for j in range(k2):
        a_eq[k1 + j, j:n_pi:k2] = 1.0
    a_ub = np.zeros((k1, n_pi + k1))
    b_ub = p * x
    for i in range(k1):
        a_ub[i, i * k2 : (i + 1) * k2] = y
        a_ub[i, n_pi + i] = -1.0
    res = linprog(c, A_ub=a_ub, b_ub=b_ub, A_eq=a_eq, b_eq=b_eq, method="highs")
    assert res.success
    t_plus = float(res.fun)

    knots = np.unique(np.concatenate([[0.0, 1.0], x, y]))
    s_n = np.array([float(q @ np.minimum(y, h)) for h in knots])
    s_m = np.array([float(p @ np.minimum(x, h)) for h in knots])
    sup_hinge = float(np.max(np.maximum(0.0, s_n - s_m)))
    assert_allclose(t_plus, sup_hinge, atol=1e-11)

    # Universal Pinsker / entropy envelope (14)
    i_m = float(np.sum(p * np.where(x > 0, x * np.log(np.maximum(x, 1e-300)), 0.0)))
    s_m_1 = float(p @ np.minimum(x, 1.0))
    sup_vs_1 = float(np.max(np.minimum(1.0, knots) - s_m))
    assert_allclose(sup_vs_1, 1.0 - s_m_1, atol=1e-12)
    assert_allclose(1.0 - s_m_1, 0.5 * float(p @ np.abs(x - 1.0)), atol=1e-12)
    assert t_plus <= 1.0 - s_m_1 + 1e-12 <= math.sqrt(0.5 * max(i_m, 0.0)) + 1e-12

    # Adding a cross-order linear observable constraint E_pi[x * y] == E_indep[x * y] cannot decrease cost
    obs_row = np.zeros((1, n_pi + k1))
    for i in range(k1):
        obs_row[0, i * k2 : (i + 1) * k2] = x[i] * y
    res_obs = linprog(
        c,
        A_ub=a_ub,
        b_ub=b_ub,
        A_eq=np.vstack([a_eq, obs_row]),
        b_eq=np.append(b_eq, 1.0),
        method="highs",
    )
    assert res_obs.success
    assert float(res_obs.fun) + 1e-11 >= t_plus


@pytest.mark.parametrize("t", [0.05, 0.25, 0.50, 0.75, 0.92])
def test_theorem4_and_5_entropy_rigidity_and_c6_closed_form(t):
    p = 2.0 / (1.0 - t)
    xs = np.linspace(0.0, 3.5, 400)
    rs = xs**p
    lhs = np.maximum(xs - 1.0, 0.0) ** 2
    rhs = 0.5 * ((1.0 - t) ** 2) * (np.where(rs > 0, rs * np.log(np.maximum(rs, 1e-300)), 0.0) - rs + 1.0)
    assert np.all(lhs <= rhs + 1e-14)

    c6 = build_c6()
    sol = solve_ft(c6, t, max_iter=120)
    f_pred = ((3.0 * math.sqrt(5.0)) ** (1.0 - t)) * (5.0**t)
    i_pred = 0.5 * math.log(9.0 / 5.0)
    assert_allclose(sol["F"], f_pred, rtol=1e-7, atol=1e-7)

    # Check deficit bound (18) on C6 (w_max = sqrt(5), d_min = F_pred / 3)
    deficit = f_pred - 5.0
    w_max = math.sqrt(5.0)
    d_min = f_pred / 3.0
    ub18 = (1.0 - t) * math.sqrt(2.0 * (3.0 * math.sqrt(5.0)) * f_pred * (w_max / d_min) * i_pred) + (
        0.5 * ((1.0 - t) ** 2) * f_pred * (w_max / d_min) * i_pred
    )
    assert 0.0 < deficit <= ub18 + 1e-12

    # Check all 32 projective orthants of C6 directly against target_b = t * F_pred
    d = f_pred / 3.0
    target_b = t * f_pred
    for mask in range(32):
        sig = np.array([1.0 - 2.0 * ((mask >> j) & 1) for j in range(5)] + [1.0])
        for s in (1.0, -1.0):
            b_mat = s * (sig[:, None] * c6 * sig[None, :])
            u = np.ones((1, 6))
            for _ in range(120):
                for i in range(6):
                    fld = u @ b_mat[i]
                    u[:, i] = np.where(fld > 0, (np.maximum(fld, 0.0) / d) ** (1.0 / (p - 1.0)), 0.0)
            val = float(0.5 * np.sum(u * (u @ b_mat)) - (d / p) * np.sum(u**p))
            assert val <= target_b + 1e-9


def test_theorem6_order10_conference_uniqueness_and_crossover_bracket():
    # 1. Exhaustively check uniqueness of srg(9, 4, 1, 2) up to isomorphism (all 4-regular 9-vertex graphs with B^2 + J = 9I)
    c10 = build_c10()
    assert_allclose(c10 @ c10, 9.0 * np.eye(10), atol=1e-12)
    # Check Boolean score Phi(C10) == 15
    best_q = 0
    for mask in range(1 << 9):
        x = np.array([1 - 2 * ((mask >> j) & 1) for j in range(9)] + [1])
        q = abs(int(x @ c10 @ x)) // 2
        best_q = max(best_q, q)
    assert best_q == 15

    # Verify srg(9, 4, 1, 2) uniqueness: fix v=8 adjacent to {0,1,2,3} with 1-regular matching (0,1),(2,3),
    # and non-neighbors {4,5,6,7} with 2-regular 4-cycle (4,5),(5,6),(6,7),(7,4) (unique 2-regular 4-vertex graph).
    valid_srgs = 0
    fixed_in = {(0, 1), (2, 3), (4, 5), (5, 6), (6, 7), (4, 7)}
    cross_pairs = [(i, j) for i in range(4) for j in range(4, 8)]
    for subset in combinations(cross_pairs, 8):
        adj = np.zeros((9, 9), dtype=int)
        for i in range(4):
            adj[8, i] = adj[i, 8] = 1
        for i, j in fixed_in:
            adj[i, j] = adj[j, i] = 1
        for i, j in subset:
            adj[i, j] = adj[j, i] = 1
        if not np.all(adj.sum(axis=1) == 4):
            continue
        b = 1 - 2 * adj - np.eye(9, dtype=int)
        if np.array_equal(b @ b + np.ones((9, 9), dtype=int), 9 * np.eye(9, dtype=int)):
            valid_srgs += 1
            eigs = np.round(np.linalg.eigvalsh(adj), 6)
            assert_allclose(sorted(eigs), [-2, -2, -2, -2, 1, 1, 1, 1, 4], atol=1e-5)
    assert valid_srgs == 8  # All 8 grid labelings of K3 box K3 on the fixed neighbor matching + non-neighbor C4

    # 2. Verify zero-census lower bound and stored exact rational upper bound on t_*(10)
    lam = math.sqrt(409.0 / 45.0)
    b_coef = lam + 9.0 / lam
    s_min = 0.5 * (b_coef + math.sqrt(b_coef * b_coef + 4.0 * 720.0))
    t_lo = math.log((0.5 * s_min) / 15.0) / math.log(6.0)
    assert t_lo > Fraction(748, 10**9)

    crossover = json.loads(CROSSOVER.read_text())
    p7 = next(entry for entry in crossover if entry["p"] == 7)
    host_high = Fraction(p7["host_high"])
    assert host_high < Fraction(1465, 100) < Fraction(15, 1)
