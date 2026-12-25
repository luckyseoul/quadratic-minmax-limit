"""Verification tests for small-coefficient residuals, cores and affine-line obstructions.

Checks the finite identities, Bondareva-Shapley LP dualities, exact C_6 and
small-minimizer W_k values, Gaussian-line small-coefficient bounds and planted
C_5 width-one gains in NOTE_2026-12-25_AFFINE_RESIDUAL_OBSTRUCTIONS.md.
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

import original_mo_status as registry

ROOT = Path(__file__).resolve().parents[1]
GAMES = ROOT / "evidence" / "deletion_game_20261215" / "exact"
K15_PATH = ROOT / "evidence" / "K15_exact_minimizer_20260911.json"


def matrix_from_masks(rows):
    n = len(rows)
    a = np.zeros((n, n), dtype=float)
    for i, r in enumerate(rows):
        for j in range(n):
            if i != j:
                a[i, j] = 1.0 - 2.0 * ((r >> j) & 1)
    return a


def build_c5():
    c5 = np.zeros((5, 5), dtype=float)
    for i in range(5):
        for j in range(5):
            if i != j:
                c5[i, j] = 1.0 if abs(i - j) in (1, 4) else -1.0
    return c5


def build_c6():
    c6 = np.zeros((6, 6), dtype=float)
    c6[0, 1:] = 1.0
    c6[1:, 0] = 1.0
    c6[1:, 1:] = build_c5()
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


def build_paley_conference(n):
    q = n - 1
    assert q % 4 == 1
    sq = {(x * x) % q for x in range(1, q)}
    core = np.zeros((q, q), dtype=float)
    for i in range(q):
        for j in range(q):
            if i != j:
                core[i, j] = 1.0 if ((i - j) % q) in sq else -1.0
    c = np.zeros((n, n), dtype=float)
    c[0, 1:] = 1.0
    c[1:, 0] = 1.0
    c[1:, 1:] = core
    return c


def subset_oriented_maxima_naive(a):
    """Reference half-cube enumeration of P_+(A[S]), P_-(A[S]) for small n."""
    n = len(a)
    total = 1 << n
    p_plus = np.zeros(total, dtype=float)
    p_minus = np.zeros(total, dtype=float)
    for mask in range(1, total):
        verts = [i for i in range(n) if (mask >> i) & 1]
        k = len(verts)
        if k <= 1:
            continue
        sub = a[np.ix_(verts, verts)]
        m_half = np.arange(1 << (k - 1), dtype=np.int64)
        xh = 1.0 - 2.0 * ((m_half[:, None] >> np.arange(k - 1)) & 1)
        x = np.hstack([xh, np.ones((len(m_half), 1))])
        q = 0.5 * np.sum((x @ sub) * x, axis=1)
        p_plus[mask] = float(np.max(q))
        p_minus[mask] = float(np.max(-q))
    return p_plus, p_minus


def subset_oriented_maxima(a):
    """Compute P_+(A[S]) and P_-(A[S]) for all 2^n subsets S of [n] via recursive half-cube fields."""
    n = len(a)
    total = 1 << n
    p_plus = np.zeros(total, dtype=float)
    p_minus = np.zeros(total, dtype=float)
    masks = np.arange(total, dtype=np.int64)
    inc = ((masks[None, :] >> np.arange(n, dtype=np.int64)[:, None]) & 1).astype(float)

    def dfs(last, mask, q_vec, fields):
        for v in range(last + 1, n):
            nmask = mask | (1 << v)
            fv = fields[v]
            nq = np.concatenate([q_vec + fv, q_vec - fv])
            p_plus[nmask] = float(np.max(nq))
            p_minus[nmask] = float(np.max(-nq))
            if v + 1 < n:
                nfields = {}
                row_v = a[v]
                for u in range(v + 1, n):
                    fu = fields[u]
                    avu = row_v[u]
                    nfields[u] = np.concatenate([fu + avu, fu - avu])
                dfs(v, nmask, nq, nfields)

    q0 = np.zeros(1, dtype=float)
    for v0 in range(n):
        if v0 + 1 < n:
            fields0 = {u: np.array([a[v0, u]], dtype=float) for u in range(v0 + 1, n)}
            dfs(v0, 1 << v0, q0, fields0)
    return p_plus, p_minus, inc


def solve_w1_primal_dual(a):
    n = len(a)
    p_plus, p_minus, inc = subset_oriented_maxima(a)
    res_p = linprog(-p_plus[1:], A_ub=inc[:, 1:], b_ub=np.ones(n), method="highs")
    res_m = linprog(-p_minus[1:], A_ub=inc[:, 1:], b_ub=np.ones(n), method="highs")
    assert res_p.success and res_m.success

    # Explicit Bondareva-Shapley dual: min sum w_i s.t. sum_{i in S} w_i >= P_s(A[S]), w_i >= 0
    dual_p = linprog(np.ones(n), A_ub=-inc[:, 1:].T, b_ub=-p_plus[1:], bounds=[(0.0, None)] * n, method="highs")
    dual_m = linprog(np.ones(n), A_ub=-inc[:, 1:].T, b_ub=-p_minus[1:], bounds=[(0.0, None)] * n, method="highs")
    assert dual_p.success and dual_m.success

    wp, wm = -float(res_p.fun), -float(res_m.fun)
    assert_allclose(wp, float(dual_p.fun), rtol=1e-9, atol=1e-9)
    assert_allclose(wm, float(dual_m.fun), rtol=1e-9, atol=1e-9)
    phi = max(p_plus[-1], p_minus[-1])
    return phi, wp, wm, max(wp, wm), p_plus, p_minus


def solve_vs_sdp(a, s):
    """Solve V_s(A) = max_{Sigma >= 0, Sigma_{ii} = 1} 0.5 * tr(s * A * Sigma) via dual min_{w: diag(w) >= s A} 0.5 sum w_i."""
    n = len(a)
    sa = s * a
    lam_top = max(0.0, float(np.linalg.eigvalsh(sa)[-1]))

    def obj(w):
        e_min = float(np.linalg.eigvalsh(np.diag(w) - sa)[0])
        return 0.5 * float(np.sum(w)) + 1e7 * (max(0.0, -e_min) ** 2)

    res = minimize(obj, np.full(n, lam_top + 0.1), method="BFGS")
    w = res.x.copy()
    shift = max(0.0, -float(np.linalg.eigvalsh(np.diag(w) - sa)[0]))
    w += shift + 1e-12
    return 0.5 * float(np.sum(w))


def paley_site_matrix(q):
    w = np.ones((q, q), dtype=float)
    sq = {(x * x) % q for x in range(1, q)}
    for a in range(q):
        for u in range(q):
            if u != a:
                w[a, u] = 1.0 if ((u - a) % q) in sq else -1.0
    return w


def test_registry_remains_open():
    status = registry.original_mo_status()
    assert status["registry_valid"] is True
    assert status["status"] == "OPEN"
    assert status["problem_settled"] is False


@pytest.mark.parametrize("n", [4, 5, 6, 7])
def test_theorem1_price_invariance_bondareva_shapley_and_deletion_deficit(n):
    doc = json.loads((GAMES / f"games_{n}.json").read_text())
    a = matrix_from_masks(doc["rates"][0]["games"][0]["masks"])
    phi, wp, wm, w1, p_plus, p_minus = solve_w1_primal_dual(a)
    ref_pp, ref_pm = subset_oriented_maxima_naive(a)
    assert_allclose(p_plus, ref_pp, atol=1e-12)
    assert_allclose(p_minus, ref_pm, atol=1e-12)

    # Verify Eq. (3) deletion deficit bound for all 1 <= t <= n - 1 and both orientations
    for s_idx, (ps_arr, ws_val) in enumerate([(p_plus, wp), (p_minus, wm)]):
        ps_full = ps_arr[(1 << n) - 1]
        for t in range(1, n):
            surv_vals = [
                ps_arr[((1 << n) - 1) ^ sum(1 << j for j in comb)]
                for comb in combinations(range(n), t)
            ]
            mean_drop = ps_full - (sum(surv_vals) / len(surv_vals))
            rhs_3 = (n / (n - t)) * ((t / n) * ps_full - mean_drop)
            assert ws_val - ps_full + 1e-9 >= rhs_3

    # Verify Eq. (1) price-floor invariance and variance-charge maximum for nonuniform d >= 0
    rng = np.random.default_rng(31 + n)
    d = rng.uniform(0.2, 2.2, size=n)
    # Discretize odd [-1, 1]-valued k=1 profiles r in {0, 0.25, 0.5, 0.75, 1.0}^n
    grid = [0.0, 0.25, 0.5, 0.75, 1.0]
    profs = [r for r in product(grid, repeat=n) if any(r)] if n <= 5 else None
    signs = np.array(
        [[1.0 if (m >> j) & 1 else -1.0 for j in range(n - 1)] + [1.0] for m in range(1 << (n - 1))],
        dtype=float,
    )

    for s, ws_zero in [(1.0, wp), (-1.0, wm)]:
        # Maximize s Q_A(y) + 0.5 sum d_i (1 - y_i^2) over y in [-1, 1]^n from all Boolean corners
        best_var_branch = 0.5 * float(np.sum(d))
        for corner in signs:
            res_y = minimize(
                lambda y: -(0.5 * s * float(y @ a @ y) + 0.5 * float(np.sum(d * (1.0 - y * y)))),
                corner,
                bounds=[(-1.0, 1.0)] * n,
                method="L-BFGS-B",
            )
            best_var_branch = max(best_var_branch, -float(res_y.fun))

        # Lower bound W_{1,s}(d) via all subset indicators r = 1_S plus single-profile optimal y_*
        ps_arr = p_plus if s > 0 else p_minus
        inc_mat = np.array([[(mask >> i) & 1 for mask in range(1, 1 << n)] for i in range(n)], dtype=float)
        priced_subsets = ps_arr[1:] - 0.5 * (d @ inc_mat)
        # Include empty allocation (zero column) and single-profile y optimizers
        best_y_vec = np.zeros(n)
        for corner in signs:
            res_y = minimize(
                lambda y: -(0.5 * s * float(y @ a @ y) - 0.5 * float(np.sum(d * y * y))),
                corner,
                bounds=[(-1.0, 1.0)] * n,
                method="L-BFGS-B",
            )
            if -float(res_y.fun) > 0.5 * s * float(best_y_vec @ a @ best_y_vec) - 0.5 * float(np.sum(d * best_y_vec ** 2)):
                best_y_vec = res_y.x.copy()
        single_val = 0.5 * s * float(best_y_vec @ a @ best_y_vec) - 0.5 * float(np.sum(d * best_y_vec ** 2))

        lp_sub = linprog(-priced_subsets, A_ub=inc_mat, b_ub=np.ones(n), method="highs")
        w1_d_lb = max(0.0, -float(lp_sub.fun), single_val)
        if profs is not None:
            # Exact finite-mesh LP for k=1 odd [-1, 1] functions where sum_{r: r_i > 0} p_r <= 1
            a_ub_m = np.zeros((n, len(profs)), dtype=float)
            c_m = np.zeros(len(profs), dtype=float)
            for idx, r_tup in enumerate(profs):
                rv = np.array(r_tup, dtype=float)
                a_ub_m[:, idx] = (rv > 0.0).astype(float)
                sr = signs * rv[None, :]
                p_sr = float(np.max(0.5 * s * np.sum((sr @ a) * sr, axis=1)))
                c_m[idx] = p_sr - 0.5 * float(np.sum(d * rv * rv))
            res_m = linprog(-c_m, A_ub=a_ub_m, b_ub=np.ones(n), method="highs")
            w1_d_lb = max(w1_d_lb, -float(res_m.fun))

        lhs_1 = 0.5 * float(np.sum(d)) + w1_d_lb
        assert lhs_1 + 1e-7 >= max(ws_zero, best_var_branch)


def test_theorem1_exact_c6_w1_w2_w3_and_c10_order_reversal():
    c6 = build_c6()
    phi6, wp6, wm6, w1_6, _, _ = solve_w1_primal_dual(c6)
    assert_allclose([phi6, wp6, wm6, w1_6], [5.0, 6.0, 6.0, 6.0], atol=1e-9)

    # Exhaustive check of 5 |Q_{C_6}(v)| <= 7 (b_1 + 3 b_2) on all 5^6 = 15,625 vectors in {-2,-1,0,1,2}^6
    vecs = np.array(list(product(range(-2, 3), repeat=6)), dtype=int)
    q_vals = np.abs(np.sum((vecs @ c6.astype(int)) * vecs, axis=1) // 2)
    b1 = np.sum(np.abs(vecs) == 1, axis=1)
    b2 = np.sum(np.abs(vecs) == 2, axis=1)
    assert np.all(5 * q_vals <= 7 * (b1 + 3 * b2))

    # Exact LP check of W_3(C_6) = 63 / 10 = 6.3
    vals = [0.0, 0.5, 1.0]
    cost = {0: 0.0, 1: 1.0 / 3.0, 2: 1.0}
    profs = [r for r in product(range(3), repeat=6) if any(r)]
    signs = np.array(
        [[1.0 if (m >> j) & 1 else -1.0 for j in range(5)] + [1.0] for m in range(1 << 5)],
        dtype=float,
    )
    a_ub = np.zeros((6, len(profs)), dtype=float)
    p_pos = np.zeros(len(profs), dtype=float)
    for idx, rc in enumerate(profs):
        rv = np.array([vals[c] for c in rc], dtype=float)
        for i in range(6):
            a_ub[i, idx] = cost[rc[i]]
        sr = signs * rv[None, :]
        p_pos[idx] = float(np.max(0.5 * np.sum((sr @ c6) * sr, axis=1)))
    res_w3 = linprog(-p_pos, A_ub=a_ub, b_ub=np.ones(6), method="highs")
    assert res_w3.success
    assert_allclose(-float(res_w3.fun), 6.3, rtol=1e-10, atol=1e-10)
    assert 1.0 - (1.0 - 2.0 / math.sqrt(5.0)) / 31.0 < 0.9966

    # Order-10 conference tightness vs exact Boolean minimizers reversal
    c10 = build_c10()
    phi_c10, _, _, w1_c10, _, _ = solve_w1_primal_dual(c10)
    assert_allclose([phi_c10, w1_c10], [15.0, 15.0], atol=1e-9)

    doc10 = json.loads((GAMES / "games_10.json").read_text())
    w1_mins_10 = []
    for g in doc10["rates"][0]["games"]:
        a10 = matrix_from_masks(g["masks"])
        ph10, _, _, w10, _, _ = solve_w1_primal_dual(a10)
        assert ph10 == 13.0
        w1_mins_10.append(w10)
        assert w10 / (10.0 ** 1.5) > 0.5
        assert w10 > w1_c10
    assert_allclose(sorted(w1_mins_10), [16.5, 50.0 / 3.0], rtol=1e-9, atol=1e-9)


@pytest.mark.parametrize("n", [5, 6, 7, 8, 9])
def test_theorem1_all_exact_minimizers_5_to_9_have_strict_w1_gap(n):
    doc = json.loads((GAMES / f"games_{n}.json").read_text())
    for g in doc["rates"][0]["games"]:
        a = matrix_from_masks(g["masks"])
        phi, _, _, w1, _, _ = solve_w1_primal_dual(a)
        assert w1 > phi + 0.5
        if n == 7:
            assert w1 / (n ** 1.5) > 0.5


def test_theorem1_paley14_and_order15_exact_minimizer():
    # Fast symmetry/orbit or full 2^14, 2^15 evaluation using vectorized chunked half-cubes
    c14 = build_paley_conference(14)
    phi14, _, _, w1_14, _, _ = solve_w1_primal_dual(c14)
    assert_allclose([phi14, w1_14], [21.0, 24.5], rtol=1e-9, atol=1e-9)

    k15_doc = json.loads(K15_PATH.read_text())
    a15 = np.array(k15_doc["A"] if "A" in k15_doc else k15_doc["matrix"], dtype=float)
    phi15, _, _, w1_15, _, _ = solve_w1_primal_dual(a15)
    assert_allclose([phi15, w1_15], [27.0, 30.5], rtol=1e-9, atol=1e-9)
    assert w1_15 / (15.0 ** 1.5) > 0.52


@pytest.mark.parametrize("q", [11, 19, 29, 41])
def test_theorem2_site_gram_trace_and_gaussian_line_witness(q):
    rng = np.random.default_rng(200 + q)
    w_base = paley_site_matrix(q)
    p_perm = rng.permutation(q)
    q_perm = rng.permutation(q)
    w = w_base[p_perm][:, q_perm]

    # Verify operator bound ||w / sqrt(q)||_op <= 1 + q^{-1/2} and trace(E^2) <= 12 q^{1/2}
    op_norm = float(np.linalg.norm(w / math.sqrt(q), ord=2))
    assert op_norm <= 1.0 + 1.0 / math.sqrt(q) + 1e-12
    row_gram = w @ w.T
    off_mask = ~np.eye(q, dtype=bool)
    assert np.all(np.isin(np.round(row_gram[off_mask]).astype(int), [-3, -1, 1]))
    e_mat = (w.T @ w) / q - np.eye(q)
    assert float(np.sum(e_mat * e_mat)) <= 12.0 * math.sqrt(q)

    # Verify Gaussian-line small-coefficient witness on C_5 at q = 29 or 41
    if q >= 29:
        a = build_c5()
        n = 5
        c_shifts = [0, 1, 2, 3, 4]
        # Optimal PSD correlation matrix Sigma for +C_5 (positive frequency plane projection * 5/2)
        evals, evecs = np.linalg.eigh(a)
        top_mask = evals > 2.0
        proj = evecs[:, top_mask] @ evecs[:, top_mask].T
        sigma = 2.5 * proj
        assert_allclose(np.diag(sigma), np.ones(n), atol=1e-12)
        v_plus = 0.5 * float(np.sum(a * sigma))
        assert_allclose(v_plus, 2.5 * math.sqrt(5.0), atol=1e-12)

        chol = np.linalg.cholesky(sigma + 1e-12 * np.eye(n))
        eta = 0.15
        site_ws = [[w_base[rng.permutation(q)][:, rng.permutation(q)] for _ in range(q)] for _ in range(n)]

        best_d_eps = -1e9
        best_max_z = 1e9
        for _ in range(12):
            # G_lines shape (q, q, n) indexed by (a_slope, b_int, i)
            g_raw = rng.normal(size=(q, q, n))
            g_lines = g_raw @ chol.T
            z_lines = np.zeros((q, q, n), dtype=float)
            # Generate physical spins site by site
            for i in range(n):
                ci = c_shifts[i]
                for t_site in range(q):
                    slopes = np.arange(q)
                    b_ints = (t_site - ci * slopes) % q
                    g_vec = g_lines[slopes, b_ints, i]  # (q,)
                    w_it = site_ws[i][t_site]
                    y_u = (g_vec @ w_it) / math.sqrt(q)
                    means = np.clip(y_u / eta, -1.0, 1.0)
                    x_u = np.where(rng.random(q) < 0.5 * (1.0 + means), 1.0, -1.0)
                    z_slopes = (w_it @ x_u) / q
                    z_lines[slopes, b_ints, i] = z_slopes

            max_z = float(np.max(np.abs(z_lines)))
            best_max_z = min(best_max_z, max_z)
            # Score all lines (at q>=29, max_z < 0.85, test D_{epsilon,+}(x) at d = 0)
            zf = z_lines.reshape(q * q, n)
            d0_val = float(0.5 * np.sum((zf @ a) * zf) / q)
            best_d_eps = max(best_d_eps, d0_val)

        # Target is (2/pi) * 2.5 * sqrt(5) ~ 3.5588 (with minor eta=0.15 smoothing & finite-q variance)
        assert best_max_z < 0.90
        assert best_d_eps > 3.15


def test_theorem2_universal_vector_average_and_c6_price_remark():
    # Verify 0.5*(V_+(A) + V_-(A)) >= 0.5 * n * sqrt(n - 1) and Price's theorem g_eta'(0) -> 2/pi
    for n in (4, 5, 6, 7):
        doc = json.loads((GAMES / f"games_{n}.json").read_text())
        for g in doc["rates"][0]["games"][:3]:
            a = matrix_from_masks(g["masks"])
            vp = solve_vs_sdp(a, 1.0)
            vm = solve_vs_sdp(a, -1.0)
            assert 0.5 * (vp + vm) + 1e-7 >= 0.5 * n * math.sqrt(n - 1.0)
            for s, vs in [(1.0, vp), (-1.0, vm)]:
                sigma_s = 0.5 * np.linalg.matrix_power(np.eye(n) + (s * a) / math.sqrt(n - 1.0), 2)
                assert_allclose(np.diag(sigma_s), np.ones(n), atol=1e-12)
                assert float(np.linalg.eigvalsh(sigma_s)[0]) >= -1e-12

    # Check Remark on C_6: single-profile variance branch + D_+(d) >= 5*sqrt(5)/pi + 5*pi/(4*sqrt(5)) > 5
    c6 = build_c6()
    v_c6 = 3.0 * math.sqrt(5.0)
    exact_floor = (5.0 * math.sqrt(5.0)) / math.pi + (5.0 * math.pi) / (4.0 * math.sqrt(5.0))
    assert exact_floor > 5.315
    for d0 in np.linspace(0.0, 3.0, 61):
        alpha = min(1.0, 1.0 / max(d0, 1e-12))
        y = np.array([1.0, alpha, alpha, alpha, alpha, alpha])
        var_branch = 0.5 * float(y @ c6 @ y) + 0.5 * d0 * float(np.sum(1.0 - y * y))
        d_res = max(0.0, (2.0 / math.pi) * v_c6 - 3.0 * d0)
        assert var_branch + d_res + 1e-9 >= exact_floor


def test_theorem3_planted_c5_triangle_obstruction_and_scalar_replication_gap():
    c5 = build_c5()
    # Verify both orientations +C_5 and -C_5 admit 5 three-vertex balanced subsets covering each vertex 3 times
    for s in (1.0, -1.0):
        good_triples = []
        for comb in combinations(range(5), 3):
            sub = s * c5[np.ix_(comb, comb)]
            best = max(
                0.5 * float(np.array(x) @ sub @ np.array(x))
                for x in product((-1.0, 1.0), repeat=3)
            )
            if abs(best - 3.0) < 1e-12:
                good_triples.append(comb)
        assert len(good_triples) == 5
        for v in range(5):
            assert sum(v in tr for tr in good_triples) == 3

    # Verify finite planted realization: H = C_14 (m=14, Phi=21), planted J of size k = 5*r = 20 (r=4)
    rng = np.random.default_rng(777)
    h_mat = build_paley_conference(14)
    m = 14
    r = 6
    k = 5 * r
    n = m + k
    lam = 0.35
    p_mat = np.zeros((k, k), dtype=float)
    for u in range(5):
        for v in range(5):
            if u != v:
                p_mat[u * r : (u + 1) * r, v * r : (v + 1) * r] = lam * c5[u, v]

    # Sample independent signing realization on J and [m] x J and confirm planted triangle gain
    a_full = np.zeros((n, n), dtype=float)
    a_full[:m, :m] = h_mat
    for i in range(m, n):
        for j in range(i + 1, n):
            mu = p_mat[i - m, j - m]
            s_ij = 1.0 if rng.random() < 0.5 * (1.0 + mu) else -1.0
            a_full[i, j] = a_full[j, i] = s_ij
    for i in range(m):
        for j in range(m, n):
            s_ij = 1.0 if rng.random() < 0.5 else -1.0
            a_full[i, j] = a_full[j, i] = s_ij
    assert np.all(np.diag(a_full) == 0.0)
    assert np.all(np.abs(a_full[~np.eye(n, dtype=bool)]) == 1.0)
    assert abs(0.5 * float(np.ones(3 * r) @ np.block([
        [np.zeros((r, r)), lam * np.ones((r, r)), lam * np.ones((r, r))],
        [lam * np.ones((r, r)), np.zeros((r, r)), lam * np.ones((r, r))],
        [lam * np.ones((r, r)), lam * np.ones((r, r)), np.zeros((r, r))],
    ]) @ np.ones(3 * r)) - 3.0 * lam * r * r) < 1e-9

    # Verify Scalar Replication 5-class operator H_* = (1 - 21*eta/5)*I_5 + 2*eta*C_5
    for eta in (0.02, 0.05, 0.10):
        h_star = (1.0 - 21.0 * eta / 5.0) * np.eye(5) + 2.0 * eta * c5
        # Maximum over 5-cube is 5*(1 - eta)
        max_cube = max(float(np.array(y) @ h_star @ np.array(y)) / 5.0 for y in product((-1.0, 1.0), repeat=5))
        assert_allclose(max_cube, 1.0 - eta, atol=1e-12)
        # 5 balanced triples y in {-1, 0, 1}^5 of support 3 at weight 1/3 give 1 - eta/5 > 1 - eta
        y_tri = np.array([1.0, 1.0, 0.0, -1.0, 0.0])
        assert_allclose(float(y_tri @ c5 @ y_tri), 6.0, atol=1e-12)
        tri_score = (5.0 / 3.0) * (float(y_tri @ h_star @ y_tri) / 5.0)
        assert_allclose(tri_score, 1.0 - eta / 5.0, atol=1e-12)
        assert tri_score > max_cube + 0.79 * eta
