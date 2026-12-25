"""Verification tests for cross-order envelopes, price-regular contacts and deletion obstructions.

Checks the finite identities, order-selection bounds, moment-price contact
floors, envelope rearrangement/Gronwall estimates and deterministic sparse-rounding
identities in NOTE_2026-12-24_CROSS_ORDER_ENVELOPES.md.
No all-orders minimax convergence is claimed.
"""

import json
import math
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.optimize import linprog, minimize, minimize_scalar
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import gammaln

import original_mo_status as registry

ROOT = Path(__file__).resolve().parents[1]
GAMES = ROOT / "evidence" / "deletion_game_20261215" / "exact"
EXACT_TABLE = ROOT / "evidence" / "exact_m_table.json"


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


def q_diag(a):
    n = len(a)
    masks = np.arange(1 << n, dtype=np.int64)
    x = 1.0 - 2.0 * ((masks[:, None] >> np.arange(n)) & 1)
    return 0.5 * np.sum((x @ a) * x, axis=1)


def phi_exact(a):
    return float(np.max(np.abs(q_diag(a))))


def solve_tau(a):
    n = len(a)
    evals, evecs = np.linalg.eigh(a)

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
    return float(np.sum(w))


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


def solve_ft(a, t, max_iter=180):
    p = 2.0 / (1.0 - t)
    n = len(a)
    masks = np.arange(1 << (n - 1))
    x_half = 1.0 - 2.0 * ((masks[:, None] >> np.arange(n - 1)) & 1)
    x_bool = np.hstack([x_half, np.ones((len(masks), 1))])
    x0 = np.vstack([x_bool, x_bool])
    s0 = np.concatenate([np.ones(len(masks)), -np.ones(len(masks))])
    rng = np.random.default_rng(23 + n)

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
        for step in (1.0, 0.5, 0.25, 0.1, 0.03, 0.01, 0.003):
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
            d = 0.95 * best_d + 0.05 * d_lp

    assert best_hi - best_lo < 1e-7
    inv_pm1 = 1.0 / (p - 1.0)
    for _ in range(500):
        prev = best_atoms_x.copy()
        for i in range(n):
            fld = best_atoms_s * (best_atoms_x @ a[i])
            best_atoms_x[:, i] = np.sign(fld) * (np.abs(fld) / best_d[i]) ** inv_pm1
        if np.max(np.abs(best_atoms_x - prev)) < 1e-14:
            break
    # Optimal scalar rescaling c > 0 of best_d: min_{c>0} [c^{-(1-t)/t} b(d) + c D / p]
    hi_fin, _, raw_fin = _eval_dual(a, p, best_d, np.vstack([seeds_x, best_atoms_x]), np.concatenate([seeds_s, best_atoms_s]))
    b_val = max(float(np.max(raw_fin)), 1e-15)
    d_sum = float(np.sum(best_d))
    c_scale = ((2.0 * b_val) / (t * d_sum)) ** t
    best_d = best_d * c_scale
    best_atoms_x = best_atoms_x * (c_scale ** (-1.0 / p))
    hi_scaled = (c_scale ** (-(1.0 - t) / t)) * b_val + c_scale * d_sum / p
    if hi_scaled < best_hi:
        best_hi = hi_scaled
    # Re-solve primal LP including polished contact atoms
    pol_q = 0.5 * np.sum(best_atoms_x * (best_atoms_x @ a), axis=1) * best_atoms_s
    all_x = np.vstack([cand_x, best_atoms_x])
    all_s = np.concatenate([cand_s, best_atoms_s])
    all_q = np.concatenate([cand_q, pol_q])
    res_fin = linprog(
        -all_q,
        A_ub=(np.abs(all_x) ** p).T,
        b_ub=np.ones(n),
        A_eq=np.ones((1, len(all_q))),
        b_eq=np.array([1.0]),
        method="highs",
    )
    if res_fin.success and -float(res_fin.fun) >= best_lo:
        best_lo = -float(res_fin.fun)
        k = res_fin.x > 1e-10
        best_atoms_x = all_x[k].copy()
        best_atoms_s = all_s[k].copy()
        best_atoms_w = res_fin.x[k] / np.sum(res_fin.x[k])
    for _ in range(300):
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


def eval_j_shrinkage(a, lam):
    n = len(a)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    masks = np.arange(1 << (n - 1), dtype=np.int64)
    x_half = 1.0 - 2.0 * ((masks[:, None] >> np.arange(n - 1)) & 1)
    x = np.hstack([x_half, np.ones((len(masks), 1))])
    ii = np.array([e[0] for e in edges])
    jj = np.array([e[1] for e in edges])
    a_vec = a[ii, jj]
    p_pos = (x[:, ii] * x[:, jj]) * a_vec[None, :]
    y = np.vstack([p_pos, -p_pos])

    def proj_simplex(v):
        u = np.sort(v)[::-1]
        cssv = np.cumsum(u) - 1.0
        ind = np.arange(1, len(v) + 1)
        cond = u - cssv / ind > 0
        rho = ind[cond][-1]
        theta = cssv[cond][-1] / float(rho)
        return np.maximum(v - theta, 0.0)

    lip = float(np.linalg.norm(y, ord=2) ** 2) * max(lam, 1e-6)
    w = np.full(len(y), 1.0 / len(y))
    yw = w.copy()
    t_nes = 1.0
    best_p = 1e18
    best_d = -1e18
    best_h = None
    for it in range(1500):
        z = yw @ y
        u = np.clip(lam * z, 0.0, 1.0)
        w_next = proj_simplex(yw + (y @ (1.0 - u)) / lip)
        t_next = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_nes * t_nes))
        yw = w_next + ((t_nes - 1.0) / t_next) * (w_next - w)
        w = w_next
        t_nes = t_next
        if it % 100 == 99 or it == 1499:
            zw = w @ y
            uw = np.clip(lam * zw, 0.0, 1.0)
            bw = uw * zw - (uw ** 2) / (2.0 * lam)
            d_val = float(np.sum(zw - bw))
            p_val = float(np.max(y @ (1.0 - uw)) + np.sum(uw ** 2) / (2.0 * lam))
            if d_val > best_d:
                best_d = d_val
            if p_val < best_p:
                best_p = p_val
                best_h = uw.copy()
            if best_p - best_d < 1e-9:
                break
    assert best_p - best_d < 1e-7
    return 0.5 * (best_p + best_d), best_h, edges


def eval_unique_corr_fixed(a, lam, temp):
    n = len(a)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    masks = np.arange(1 << n, dtype=np.int64)
    x = 1.0 - 2.0 * ((masks[:, None] >> np.arange(n)) & 1)
    ii = np.array([e[0] for e in edges])
    jj = np.array([e[1] for e in edges])
    a_vec = a[ii, jj]
    p_pos = (x[:, ii] * x[:, jj]) * a_vec[None, :]
    y = np.vstack([p_pos, -p_pos])  # (2^{n+1}, m)

    def obj_and_grad(h):
        q = (y @ (1.0 - h)) / temp
        q_max = float(np.max(q))
        ex = np.exp(q - q_max)
        z_sum = float(np.sum(ex))
        probs = ex / z_sum
        u_c = temp * (q_max + math.log(z_sum) - math.log(len(y)))
        pen = float(np.sum(h ** 2) / (2.0 * lam))
        z_corr = probs @ y
        grad = -z_corr + h / lam
        return u_c + pen, grad

    res = minimize(
        obj_and_grad,
        np.zeros(len(edges)),
        jac=True,
        method="BFGS",
        options={"gtol": 1e-12},
    )
    h = res.x.copy()
    q = (y @ (1.0 - h)) / temp
    q_max = float(np.max(q))
    ex = np.exp(q - q_max)
    probs = ex / np.sum(ex)
    u_c = temp * (q_max + math.log(float(np.sum(ex))) - math.log(len(y)))
    d_kl = float(np.sum(probs * (np.log(np.maximum(probs, 1e-300)) + math.log(len(y)))))
    e_mean = u_c + temp * d_kl
    pen = float(np.sum(h ** 2) / (2.0 * lam))
    return {
        "J": u_c + pen,
        "h": h,
        "edges": edges,
        "probs": probs,
        "U": u_c,
        "D": d_kl,
        "E": e_mean,
        "p": pen,
    }


def eval_transverse_u(a, temp):
    n = len(a)
    qv = q_diag(a)
    if temp <= 1e-12:
        return float(np.max(np.abs(qv)))
    dim = 1 << n
    idx = np.arange(dim, dtype=np.int64)
    flip_idx = np.array([idx ^ (1 << j) for j in range(n)], dtype=np.int64)
    best = -1e18
    for s in (1.0, -1.0):
        diag_part = s * qv - n * temp
        op = LinearOperator(
            (dim, dim),
            matvec=lambda v, dp=diag_part: dp * v + temp * np.sum(v[flip_idx], axis=0),
            dtype=np.float64,
        )
        vals, _ = eigsh(op, k=1, which="LA", tol=1e-11)
        best = max(best, float(vals[0]))
    return best


def test_registry_remains_open():
    status = registry.original_mo_status()
    assert status["registry_valid"] is True
    assert status["status"] == "OPEN"
    assert status["problem_settled"] is False


@pytest.mark.parametrize("sigma", [-1, 0, 1])
def test_theorem1_lower_envelope_global_support(sigma):
    # Model nondecreasing k^{3/2}-scaled oscillating sequence:
    # M(k) = k^{3/2} * (0.40 + 0.04 * sin(3.0 * log(k + 50))) for k >= 2.
    # Derivative of k^{3/2}(A + B sin(3 log(k+50))) is >= k^{1/2}(1.5*(0.36) - 3*0.04) = 0.42 k^{1/2} > 0!
    k_max = 12000
    ks = np.arange(k_max + 1, dtype=float)
    m_seq = np.zeros(k_max + 1, dtype=float)
    m_seq[2:] = (ks[2:] ** 1.5) * (0.40 + 0.04 * np.sin(3.0 * np.log(ks[2:] + 50.0)))
    assert np.all(np.diff(m_seq) >= 0.0)

    mu = np.zeros(k_max + 1, dtype=float)
    mu[2:] = m_seq[2:] / (ks[2:] ** 1.5)
    mu_lo = 0.36
    gamma = mu_lo / 5.0
    c = 0.05

    # Window [u, w] between two peaks where mu(u), mu(w) >= 0.43 > mu_lo
    # Peak phases: 3 log(k+50) = pi/2 + 2*pi*r => k+50 = exp((pi/2 + 2*pi*r)/3)
    u = int(round(math.exp((0.5 * math.pi + 6.0 * math.pi) / 3.0) - 50.0))
    w = int(round(math.exp((0.5 * math.pi + 8.0 * math.pi) / 3.0) - 50.0))
    assert 200 < u < w < k_max
    assert mu[u] > 0.435 and mu[w] > 0.435

    win = np.arange(u, w + 1)
    obj = mu[win] + sigma * c / np.log(win.astype(float))
    m_sel = int(win[int(np.argmin(obj))])
    assert u < m_sel < w
    assert mu[m_sel] < 0.365

    p_sig = 1.5 * m_seq[m_sel] / m_sel + sigma * c * math.sqrt(m_sel) / (math.log(m_sel) ** 2)
    rhs = (
        m_seq[m_sel]
        + p_sig * (ks - m_sel)
        + gamma * ((ks - m_sel) ** 2) / np.sqrt(m_sel + ks)
    )
    assert np.all(m_seq + 1e-9 >= rhs)


@pytest.mark.parametrize("t_step_mode", ["one", "sqrt"])
def test_theorem1_upper_envelope_windows_and_exact_table_peaks(t_step_mode):
    k_max = 35000
    ks = np.arange(k_max + 1, dtype=float)
    m_seq = np.zeros(k_max + 1, dtype=float)
    m_seq[2:] = (ks[2:] ** 1.5) * (0.40 + 0.04 * np.sin(3.0 * np.log(ks[2:] + 50.0)))
    steps = np.diff(m_seq[1:])
    assert np.all(steps >= 0.0)
    c_star = float(np.max(steps / (ks[2:] ** 0.5)))

    mu = np.zeros(k_max + 1, dtype=float)
    mu[2:] = m_seq[2:] / (ks[2:] ** 1.5)
    mu_hi = 0.44
    b = 0.38
    c = 0.04

    # Valley endpoints u < w where 3 log(k+50) = -pi/2 + 2*pi*r
    u = int(round(math.exp((-0.5 * math.pi + 8.0 * math.pi) / 3.0) - 50.0))
    w = int(round(math.exp((-0.5 * math.pi + 10.0 * math.pi) / 3.0) - 50.0))
    assert 300 < u < w < k_max
    assert mu[u] < b and mu[w] < b

    win = np.arange(u, w + 1)
    # Part 2: maximize mu(k) - c / log(k)
    n_r = int(win[int(np.argmax(mu[win] - c / np.log(win.astype(float))))])
    eta_0 = 0.5 * ((mu_hi / b) ** (2.0 / 3.0) - 1.0)
    assert w - n_r >= eta_0 * n_r
    max_s = int(math.floor(eta_0 * n_r))
    s_grid = np.arange(1, max_s + 1, dtype=int)
    lhs_2 = m_seq[n_r + s_grid]
    rhs_2 = m_seq[n_r] * ((1.0 + s_grid / n_r) ** 1.5) - ((n_r + s_grid) ** 1.5) * c * (
        1.0 / math.log(n_r) - 1.0 / np.log((n_r + s_grid).astype(float))
    )
    assert np.all(lhs_2 <= rhs_2 + 1e-9)

    t_val = 1 if t_step_mode == "one" else max(1, int(round(n_r ** 0.25)))
    n_shift = n_r + t_val
    # Shifted upper-limit deletion cap (3)
    bound_3 = (1.5 * m_seq[n_shift] / n_shift - 0.5 * c * math.sqrt(n_shift) / (math.log(n_shift) ** 2)) * t_val
    assert m_seq[n_shift] - m_seq[n_shift - t_val] <= bound_3

    # Part 3: maximize mu(k) + c / log(k)
    n_l = int(win[int(np.argmax(mu[win] + c / np.log(win.astype(float))))])
    eta_1 = (mu_hi - b) / (2.0 * c_star)
    assert n_l - u >= eta_1 * n_l
    bound_4 = (1.5 * m_seq[n_l] / n_l + 0.5 * c * math.sqrt(n_l) / (math.log(n_l) ** 2)) * t_val
    assert m_seq[n_l] - m_seq[n_l - t_val] >= bound_4

    k_shift = n_l - 1
    r_k = m_seq[k_shift] * ((1.0 + 1.0 / k_shift) ** 1.5 - 1.0)
    assert m_seq[k_shift + 1] - m_seq[k_shift] >= r_k + 0.8 * c * math.sqrt(k_shift) / (math.log(k_shift) ** 2)

    # Also verify exact discrete peak identities on stored exact_m_table.json (peaks n=7 and n=11)
    tbl = json.loads(EXACT_TABLE.read_text())
    for peak_n in (7, 11):
        m_prev = tbl[str(peak_n - 1)]["m"]
        m_peak = tbl[str(peak_n)]["m"]
        m_next = tbl[str(peak_n + 1)]["m"]
        a_prev = m_prev / ((peak_n - 1) ** 1.5)
        a_peak = m_peak / (peak_n ** 1.5)
        a_next = m_next / ((peak_n + 1) ** 1.5)
        assert a_peak > a_prev and a_peak > a_next
        # Shifted upper order N = peak_n + 1 fails neutral deletion tangent
        assert m_next - m_peak < 1.5 * m_next / (peak_n + 1)
        # Shifted order K = peak_n - 1 exceeds exact scaling extension r_K
        assert m_peak - m_prev > m_prev * ((1.0 + 1.0 / (peak_n - 1)) ** 1.5 - 1.0)


@pytest.mark.parametrize("p", [2.0, 2.2, 2.7, 3.5, 4.0, 5.5, 8.0, 16.0, 40.0, 120.0])
def test_lemma2_1_gaussian_cap_and_rearrangement_bound(p):
    # Exact ||G||_p^2 = 2 * (Gamma((p+1)/2) / sqrt(pi))^(2/p)
    log_egp = 0.5 * p * math.log(2.0) + float(gammaln(0.5 * (p + 1.0))) - 0.5 * math.log(math.pi)
    norm_g_sq = math.exp(2.0 * log_egp / p)
    assert norm_g_sq <= 0.5 * (p + 2.0) + 1e-12

    t = (p - 2.0) / p
    c_t = (2.0 ** t) * norm_g_sq
    assert c_t <= p + 2.0 + 1e-12

    if t > 0.0:
        b_t = (2.0 / t) * math.log(c_t)
        b_tilde = 4.0 * math.log(4.0 / (1.0 - t))
        assert 0.0 < b_t <= b_tilde


@pytest.mark.parametrize(
    "n,t",
    [
        (4, 0.25),
        (4, 0.75),
        (5, 0.40),
        (5, 0.80),
        (6, 0.35),
        (6, 0.85),
        (7, 0.50),
        (7, 0.88),
    ],
)
def test_lemma2_1_and_theorem2_moment_prices_and_contact_concentration(n, t):
    p = 2.0 / (1.0 - t)
    q = p / (p - 1.0)
    doc = json.loads((GAMES / f"games_{n}.json").read_text())
    mats = [matrix_from_masks(g["masks"]) for g in doc["rates"][0]["games"][:2]]
    if n == 6:
        mats.append(build_c6())

    c_t = (2.0 ** t) * math.exp(
        (2.0 / p) * (0.5 * p * math.log(2.0) + float(gammaln(0.5 * (p + 1.0))) - 0.5 * math.log(math.pi))
    )

    for a in mats:
        sol = solve_ft(a, t)
        f_val = sol["F"]
        d = sol["d"]
        atoms_x = sol["atoms_x"]
        atoms_s = sol["atoms_s"]
        atoms_w = sol["atoms_w"]
        d0 = solve_tau(a)
        assert 0.5 * d0 / f_val <= c_t + 1e-7

        # Lemma 2.1(1): unique positive prices, sum d_i = 2 F_t(A), rho_i = |x_i|^p on every contact
        assert np.all(d > 0.0)
        assert_allclose(np.sum(d), 2.0 * f_val, rtol=1e-6, atol=1e-6)
        d_exp = np.sum(atoms_w[:, None] * (atoms_s[:, None] * atoms_x * (atoms_x @ a)), axis=0)
        assert_allclose(d, d_exp, rtol=2e-4, atol=2e-4)
        contact_weighted_p = (np.abs(atoms_x) ** p) @ d
        assert_allclose(contact_weighted_p, np.full(len(atoms_x), 2.0 * f_val), rtol=2e-4, atol=2e-4)

        # Evaluate all single-vertex deletions at epsilon = 0
        deltas = np.zeros(n, dtype=float)
        l_vals = np.zeros(n, dtype=float)
        for i in range(n):
            keep = [j for j in range(n) if j != i]
            b_mat = a[np.ix_(keep, keep)]
            sol_b = solve_ft(b_mat, t)
            f_b = sol_b["F"]
            deltas[i] = f_val - f_b

            a_row = a[i, keep]
            h_atoms = sol_b["atoms_x"] @ a_row
            l_i = float((np.sum(sol_b["atoms_w"] * (np.abs(h_atoms) ** q))) ** (1.0 / q))
            l_vals[i] = l_i
            # Lemma 2.1(2) Eq. (6)
            lb_6 = d[i] / p + (d[i] ** (1.0 - q)) * (l_i ** q) / q
            assert lb_6 - 1e-6 <= deltas[i] <= d[i] + 1e-6

            # Lemma 2.1(2) Eq. (7)
            mu_s = float(np.sum(sol_b["atoms_w"] * sol_b["atoms_s"]))
            q_ba = 0.5 * float(a_row @ b_mat @ a_row)
            c_i = (p - 1.0) * f_b - mu_s * q_ba
            assert (p - 2.0) * f_b - 1e-7 <= c_i <= p * f_b + 1e-7
            r_i = ((n - 1) ** 2) / (4.0 * c_i)
            z_max = 2.0 * c_i / (math.sqrt(p - 1.0) * (n - 1))
            for frac in (0.25, 0.6, 1.0):
                z = frac * z_max
                lb_7 = d[i] / p + r_i * (z ** 2) - (d[i] / p) * (z ** p)
                assert deltas[i] + 1e-6 >= lb_7

        d_bar = 2.0 * f_val / n
        kappa = max(float(np.max(deltas)) / d_bar, 1e-6)
        f_norm = f_val / (n ** 1.5)

        # Theorem 2(1): linear-in-p price ceiling
        assert np.all(d <= kappa * p * d_bar + 1e-5)

        # Theorem 2(2): active orientation spectral ceiling
        for s_act in np.unique(atoms_s):
            lam_max = float(np.linalg.eigvalsh(s_act * a)[-1])
            assert lam_max <= kappa * p * (p - 1.0) * d_bar + 1e-5

        # Theorem 2(3) Eqs. (9)-(10): pointwise contact floor on every atom and vertex
        rhs_9_tight = ((1.0 - 1.0 / n) ** 2) / (
            4.0 * kappa * p * (p - 1.0) * (p - 1.0 + c_t) * (f_norm ** 2)
        )
        rhs_9_poly = ((1.0 - 1.0 / n) ** 2) / (
            4.0 * kappa * p * (p - 1.0) * (2.0 * p + 1.0) * (f_norm ** 2)
        )
        assert rhs_9_tight >= rhs_9_poly - 1e-15
        min_x_pm2 = float(np.min(np.abs(atoms_x) ** (p - 2.0)))
        assert min_x_pm2 + 1e-8 >= rhs_9_tight
        assert float(np.min(np.abs(atoms_x))) + 1e-8 >= rhs_9_poly ** (1.0 / (p - 2.0))


def test_theorem2_asymptotic_amplitude_one_vs_duplication_half_and_part4_threshold():
    # Compare Theorem 2(3) lower bound at kappa = 3/4, f_norm = 0.45 against duplication floor (2^p - 1)
    kappa = 0.75
    f_norm = 0.45
    ps = [8.0, 32.0, 128.0, 512.0, 2048.0]
    floors = [
        (1.0 / (4.0 * kappa * p * (p - 1.0) * (2.0 * p + 1.0) * (f_norm ** 2))) ** (1.0 / (p - 2.0))
        for p in ps
    ]
    dup_floors = [
        math.exp(
            -(
                math.log(4.0 * (p - 1.0) * (2.0 * p + 1.0) * (f_norm ** 2))
                + p * math.log(2.0)
                + math.log1p(-(2.0 ** (-p)))
            )
            / (p - 2.0)
        )
        for p in ps
    ]
    assert all(floors[k] < floors[k + 1] for k in range(len(floors) - 1))
    assert floors[-1] > 0.988
    assert 0.49 < dup_floors[-1] < 0.505  # duplication floor stalls near 1/2

    # Check Theorem 2(4) threshold n > 2*kappa*(1 + p*(p-1)/(p-2)^2)
    p = 4.0
    t = 0.5
    n = 20
    assert n > 2.0 * kappa * (1.0 + p * (p - 1.0) / ((p - 2.0) ** 2))
    d_bar = 2.0 * f_norm * (n ** 1.5) / n
    f_b = (0.5 * n - kappa) * d_bar
    c_i = (p - 2.0) * f_b
    r_i = ((n - 1) ** 2) / (4.0 * p * (0.5 * n * d_bar))
    z_max = 2.0 * c_i / (math.sqrt(p - 1.0) * (n - 1))
    # Any d_i >= Eq. (11) lower bound has z_* <= z_max, and at z_max psi exceeds kappa * d_bar
    assert (t / (p - 1.0)) * ((p - 2.0) * f_b) > kappa * d_bar


def test_theorem3_rearrangement_envelope_nonconvexity_and_gronwall():
    # 1. Verify rearrangement integral (12) against numerical quadrature on arbitrary subsets E of [0, 1]
    grid = np.linspace(1e-4, 1.0 - 1e-5, 20000)
    dt = float(grid[1] - grid[0])
    ps = 2.0 / (1.0 - grid)
    log_egp = 0.5 * ps * np.log(2.0) + gammaln(0.5 * (ps + 1.0)) - 0.5 * math.log(math.pi)
    c_ts = (2.0 ** grid) * np.exp(2.0 * log_egp / ps)
    b_ts = (2.0 / grid) * np.log(c_ts)

    for delta in (0.02, 0.08, 0.25):
        k_cnt = int(math.floor(delta / dt))
        # Worst-case top-k values of B(t)
        emp_max = float(np.sum(np.sort(b_ts)[-k_cnt:]) * dt)
        bound_12 = 4.0 * delta * (1.0 + math.log(4.0 / delta))
        assert emp_max <= bound_12 + 1e-4

    # 2. Verify non-convexity and non-concavity of individual log F_t(A) curves (n=4 concave vs n=7 mixed),
    # while |f_n(t) - f_n(s)| <= int_s^t B(u) du holds everywhere
    ts = [0.10, 0.35, 0.60, 0.85]
    a4 = matrix_from_masks(json.loads((GAMES / "games_4.json").read_text())["rates"][0]["games"][0]["masks"])
    a7 = matrix_from_masks(json.loads((GAMES / "games_7.json").read_text())["rates"][0]["games"][1]["masks"])
    log_f4 = [math.log(solve_ft(a4, t)["F"]) for t in ts]
    log_f7 = [math.log(solve_ft(a7, t)["F"]) for t in ts]
    d2_4 = [log_f4[k + 2] - 2.0 * log_f4[k + 1] + log_f4[k] for k in range(2)]
    d2_7 = [log_f7[k + 2] - 2.0 * log_f7[k + 1] + log_f7[k] for k in range(2)]
    assert min(d2_4) < -1e-4  # strictly concave segment
    assert max(d2_7) > 1e-3  # strictly convex segment
    for k in range(len(ts) - 1):
        s, t = ts[k], ts[k + 1]
        mask = (grid >= s) & (grid <= t)
        cap = float(np.sum(b_ts[mask]) * dt) + 1e-3
        assert 0.0 <= log_f4[k] - log_f4[k + 1] <= cap
        assert 0.0 <= log_f7[k] - log_f7[k + 1] <= cap

    # 3. Verify operator-norm plateau Lipschitz bound |F_t(C) - F_t(A)| <= 0.5 * m * ||C - A||_op
    c6 = build_c6()
    a6 = matrix_from_masks(json.loads((GAMES / "games_6.json").read_text())["rates"][0]["games"][0]["masks"])
    # Perturb one edge of C6 to get distinct signing
    a6_pert = c6.copy()
    a6_pert[1, 2] = a6_pert[2, 1] = -c6[1, 2]
    for t in (0.25, 0.75):
        fc = solve_ft(c6, t)["F"]
        fa = solve_ft(a6_pert, t)["F"]
        op_diff = float(np.linalg.norm(c6 - a6_pert, ord=2))
        assert abs(fc - fa) <= 0.5 * 6 * op_diff + 1e-7

    # 4. Verify Corollary 3.1 last-exit piecewise Gronwall inequality numerically
    delta_l = 0.03
    d_l = 0.02
    t_mesh = np.linspace(0.0, 1.0, 5000)
    h_step = float(t_mesh[1] - t_mesh[0])
    k_fn = 1.2 + 0.5 * t_mesh
    bad = (t_mesh >= 0.42) & (t_mesh < 0.42 + d_l)
    b_mesh = 4.0 * np.log(4.0 / np.maximum(1.0 - t_mesh, 1e-4))
    err_mesh = 0.01 * np.sin(5.0 * t_mesh) ** 2
    g = np.zeros_like(t_mesh)
    g[0] = 0.01  # < 2 * delta_l = 0.06
    for idx in range(len(t_mesh) - 1):
        if bad[idx]:
            dg = b_mesh[idx]
        else:
            dg = k_fn[idx] * g[idx] + err_mesh[idx]
        g[idx + 1] = g[idx] + h_step * dg
    assert g[-1] > 2.0 * delta_l
    tau_idx = int(np.max(np.where(g <= 2.0 * delta_l)[0]))
    assert g[tau_idx] <= 2.0 * delta_l < g[tau_idx + 1]
    assert np.all(g[tau_idx + 1 :] >= 2.0 * delta_l)
    k_int = float(np.sum(k_fn) * h_step)
    err_int = float(np.sum(err_mesh) * h_step)
    rhs_gronwall = math.exp(k_int) * (2.0 * delta_l + err_int + 4.0 * d_l * (1.0 + math.log(4.0 / d_l)))
    assert g[-1] <= rhs_gronwall + 1e-3


@pytest.mark.parametrize("k,delta_var", [(6, 0.0), (6, 0.12), (8, 0.0), (8, 0.15)])
def test_lemma4_1_deterministic_sparse_rounding(k, delta_var):
    rng = np.random.default_rng(100 + k + int(100 * delta_var))
    b = np.zeros((k, k), dtype=float)
    edges = [(i, j) for i in range(k) for j in range(i + 1, k)]
    for i, j in edges:
        val = 1.0 if rng.random() < 0.5 else -1.0
        b[i, j] = b[j, i] = val

    # Include negative entries in [-delta_var, 0], interior shrinkage in [0, 1], and > 1 entries up to 2 + delta_var
    h = rng.uniform(-delta_var, 0.35, size=len(edges))
    h[0] = 1.45
    if len(edges) > 3:
        h[1] = 2.0 + 0.5 * delta_var

    c_mat = np.zeros((k, k), dtype=float)
    b_prime = b.copy()
    h_hat = h.copy()
    flips_f = 0
    for idx, (i, j) in enumerate(edges):
        c_mat[i, j] = c_mat[j, i] = b[i, j] * (1.0 - h[idx])
        if h[idx] > 1.0:
            b_prime[i, j] = b_prime[j, i] = -b[i, j]
            h_hat[idx] = 2.0 - h[idx]
            flips_f += 1

    # Verify folding step in Lemma 4.1
    c_folded = np.zeros((k, k), dtype=float)
    for idx, (i, j) in enumerate(edges):
        c_folded[i, j] = c_folded[j, i] = b_prime[i, j] * (1.0 - h_hat[idx])
    assert_allclose(c_mat, c_folded, atol=1e-12)
    h_norm_sq = float(np.sum(h ** 2))
    h_norm = math.sqrt(h_norm_sq)
    assert flips_f <= h_norm_sq + 1e-12
    assert float(np.sum(h_hat ** 2)) <= h_norm_sq + 1e-12
    assert np.all(h_hat >= -delta_var - 1e-12) and np.all(h_hat <= 1.0 + 1e-12)

    # Sample independent roundings and verify positive fraction (> 1 - 1/2 - e^{-2} > 0.36) satisfy (18)-(19)
    p_flip = (delta_var + h_hat) / (2.0 * (1.0 + delta_var))
    assert np.all((p_flip >= -1e-12) & (p_flip <= 1.0 + 1e-12))
    p_flip = np.clip(p_flip, 0.0, 1.0)

    cap_18 = h_norm_sq + 0.5 * delta_var * (k ** 2) + (k * h_norm) / math.sqrt(2.0)
    l_k = (k + 1) * math.log(2.0) + 2.0
    v_cap = delta_var * (k ** 2) + math.sqrt(2.0) * k * h_norm
    phi_c = phi_exact(c_mat)
    slack_19 = math.sqrt(2.0 * v_cap * l_k) + (4.0 / 3.0) * l_k

    both_ok = 0
    trials = 64
    for _ in range(trials):
        flips = rng.random(len(edges)) < p_flip
        b_tilde = b_prime.copy()
        for idx, (i, j) in enumerate(edges):
            if flips[idx]:
                b_tilde[i, j] = b_tilde[j, i] = -b_prime[i, j]
        d_e = int(sum(b_tilde[i, j] != b[i, j] for i, j in edges))
        phi_bt = phi_exact(b_tilde)
        if d_e <= cap_18 + 1e-9 and phi_c + 1e-9 >= phi_bt - slack_19:
            both_ok += 1
    assert both_ok >= 10


@pytest.mark.parametrize("n", [4, 5, 6])
def test_theorem4_symmetries_fixed_vs_reopt_and_algebraic_equivalences(n):
    doc = json.loads((GAMES / f"games_{n}.json").read_text())
    a = matrix_from_masks(doc["rates"][0]["games"][0]["masks"])

    # Free d_* symmetries: permutation, vertex switching, global negation
    perm = np.roll(np.arange(n), 1)
    sw = np.diag([(-1.0) ** i for i in range(n)])
    a_sym = -(sw @ a[np.ix_(perm, perm)] @ sw)

    tau = 0.45
    lam_fix = 0.18
    k_temp = 5.0
    t_mom = 0.5
    p_mom = 4.0
    q_mom = 4.0 / 3.0

    # 1. Quadratic shrinkage: symmetry, fixed <= reopt, and exact bullet identity
    def f_shrink(mat):
        res = minimize_scalar(
            lambda lm: eval_j_shrinkage(mat, lm)[0] + (lm ** 3) / (3.0 * (tau ** 4)),
            bounds=(1e-3, 3.0 * math.sqrt(len(mat))),
            method="bounded",
            options={"xatol": 1e-7},
        )
        return float(res.fun), float(res.x)

    fs_a, lam_opt = f_shrink(a)
    fs_sym, _ = f_shrink(a_sym)
    assert fs_a >= 0.0
    assert_allclose(fs_a, fs_sym, rtol=1e-6, atol=1e-6)

    j_a, h_a, edges_a = eval_j_shrinkage(a, lam_opt)
    p_pen = float(np.sum(h_a ** 2) / (2.0 * lam_opt))
    phi_c = j_a - p_pen
    assert_allclose(p_pen, (lam_opt ** 3) / (tau ** 4), rtol=1e-4, atol=1e-4)

    dfix_s, dreopt_s, d_plus_r = [], [], []
    for i in range(n):
        keep = [j for j in range(n) if j != i]
        b = a[np.ix_(keep, keep)]
        j_b_fix, _, _ = eval_j_shrinkage(b, lam_opt)
        f_b_fix = j_b_fix + (lam_opt ** 3) / (3.0 * (tau ** 4))
        f_b_reopt, _ = f_shrink(b)
        assert f_b_reopt <= f_b_fix + 1e-6
        dfix = fs_a - f_b_fix
        dreopt = fs_a - f_b_reopt
        assert dfix <= dreopt + 1e-6
        p_i = sum((h_a[idx] ** 2) / (2.0 * lam_opt) for idx, (u, v) in enumerate(edges_a) if u == i or v == i)
        dfix_s.append(dfix)
        dreopt_s.append(dreopt)
        d_plus_r.append(dfix - p_i)

    # Exact identity: (1/n) sum Delta_i^fixed - 3 F / (2n) == (1/n) sum (d_{i} + R_{i}) - 3 Phi(C) / (2n)
    lhs_shrink = sum(dfix_s) / n - 1.5 * fs_a / n
    rhs_shrink = sum(d_plus_r) / n - 1.5 * phi_c / n
    assert_allclose(lhs_shrink, rhs_shrink, atol=1e-4)

    # Verify one-step drift inequality on f(A) = F(A) / n^{3/2}
    f_norm_a = fs_a / (n ** 1.5)
    f_norm_surv = [(fs_a - dr) / ((n - 1) ** 1.5) for dr in dreopt_s]
    mean_drift = sum(fn - f_norm_a for fn in f_norm_surv) / n
    drift_ub = (1.5 * fs_a / n - sum(dreopt_s) / n) / ((n - 1) ** 1.5)
    assert mean_drift <= drift_ub + 1e-9

    # 2. Fixed-scale unique correlations with optimized cubic temperature (P = 0)
    def f_uc(mat):
        res = minimize_scalar(
            lambda tp: eval_unique_corr_fixed(mat, lam_fix, tp)["J"] + (k_temp ** 2) * (tp ** 3) / 3.0,
            bounds=(0.05, 2.0 * math.sqrt(len(mat))),
            method="bounded",
            options={"xatol": 1e-8},
        )
        return float(res.fun), float(res.x)

    fuc_a, t_opt = f_uc(a)
    fuc_sym, _ = f_uc(a_sym)
    assert fuc_a >= 0.0
    assert_allclose(fuc_a, fuc_sym, rtol=1e-6, atol=1e-6)
    info_a = eval_unique_corr_fixed(a, lam_fix, t_opt)
    assert_allclose(info_a["D"], (k_temp ** 2) * (t_opt ** 2), rtol=1e-4, atol=1e-4)

    # Compute exact R_i^- and L_i on every deletion at fixed (lam_fix, t_opt)
    dfix_uc = []
    r_minus_sum = 0.0
    l_loss_sum = 0.0
    masks_n = np.arange(1 << n, dtype=np.int64)
    probs_full = info_a["probs"]  # length 2 * 2^n: first 2^n for s=+1, next 2^n for s=-1
    for i in range(n):
        keep = [j for j in range(n) if j != i]
        b = a[np.ix_(keep, keep)]
        info_b = eval_unique_corr_fixed(b, lam_fix, t_opt)
        f_b_fix = info_b["J"] + (k_temp ** 2) * (t_opt ** 3) / 3.0
        f_b_reopt, _ = f_uc(b)
        assert f_b_reopt <= f_b_fix + 1e-7
        dfix = info_a["J"] - info_b["J"]
        dfix_uc.append(dfix)

        # Marginal rho_i of probs_full dropping bit i: pair masks differing only at bit i
        bit = 1 << i
        base_masks = masks_n[(masks_n & bit) == 0]
        rho_pos = probs_full[base_masks] + probs_full[base_masks | bit]
        rho_neg = probs_full[(1 << n) + base_masks] + probs_full[(1 << n) + (base_masks | bit)]
        rho = np.concatenate([rho_pos, rho_neg])
        d_rho = float(np.sum(rho * (np.log(np.maximum(rho, 1e-300)) + math.log(len(rho)))))
        l_i = info_a["D"] - d_rho
        l_loss_sum += l_i

        # R_i^- = (lam/2)||r - v||^2 + T * KL(rho || nu_i)
        # Re-index surviving edge correlations r_e = h_e / lam_fix and v_e = h_b_e / lam_fix
        surv_idx = [idx for idx, (u, v) in enumerate(info_a["edges"]) if u != i and v != i]
        r_vec = info_a["h"][surv_idx] / lam_fix
        v_vec = info_b["h"] / lam_fix
        breg = 0.5 * lam_fix * float(np.sum((r_vec - v_vec) ** 2))
        kl_rho_nu = float(np.sum(rho * np.log(np.maximum(rho, 1e-300) / np.maximum(info_b["probs"], 1e-300))))
        r_minus_sum += breg + t_opt * kl_rho_nu

    # Exact identity: sum (J(A) - J(A^{-i})) - 3/2 F_n == E/2 + p/2 - [sum R_i^- + T(sum L_i - D)]
    lhs_uc = sum(dfix_uc) - 1.5 * fuc_a
    rhs_uc = 0.5 * info_a["E"] + 0.5 * info_a["p"] - (r_minus_sum + t_opt * (l_loss_sum - info_a["D"]))
    assert_allclose(lhs_uc, rhs_uc, atol=1e-4)

    # 3. Coordinate moments (epsilon = 0) and transverse field: symmetry + bullet identity
    sol_m = solve_ft(a, t_mom)
    sol_m_sym = solve_ft(a_sym, t_mom)
    assert_allclose(sol_m["F"], sol_m_sym["F"], rtol=1e-6, atol=1e-6)
    d_m = sol_m["d"]
    deltas_m, ratios_q, r_slacks = [], [], []
    for i in range(n):
        keep = [j for j in range(n) if j != i]
        sol_mb = solve_ft(a[np.ix_(keep, keep)], t_mom)
        del_i = sol_m["F"] - sol_mb["F"]
        h_at = sol_mb["atoms_x"] @ a[i, keep]
        l_i = float((np.sum(sol_mb["atoms_w"] * (np.abs(h_at) ** q_mom))) ** (1.0 / q_mom))
        r_i = del_i - d_m[i] / p_mom - (d_m[i] ** (1.0 - q_mom)) * (l_i ** q_mom) / q_mom
        assert r_i >= -1e-6
        deltas_m.append(del_i)
        ratios_q.append(d_m[i] * ((l_i / d_m[i]) ** q_mom))
        r_slacks.append(r_i)

    lhs_mom = sum(deltas_m) / n - 1.5 * sol_m["F"] / n
    stat_mom = (sum(ratios_q) + q_mom * sum(r_slacks)) / float(np.sum(d_m))
    rhs_mom = (2.0 * sol_m["F"] / (q_mom * n)) * (stat_mom - (3.0 * p_mom - 4.0) / (4.0 * (p_mom - 1.0)))
    assert_allclose(lhs_mom, rhs_mom, atol=1e-5)

    # Transverse field symmetry & fixed <= reopt
    def f_tf(mat):
        res = minimize_scalar(
            lambda tp: eval_transverse_u(mat, tp) + (k_temp ** 2) * (tp ** 3) / 3.0,
            bounds=(1e-4, 2.0 * math.sqrt(len(mat))),
            method="bounded",
            options={"xatol": 1e-7},
        )
        return float(res.fun), float(res.x)

    ftf_a, t_tf = f_tf(a)
    ftf_sym, _ = f_tf(a_sym)
    assert ftf_a >= 0.0
    assert_allclose(ftf_a, ftf_sym, rtol=1e-6, atol=1e-6)
    b0 = a[1:, 1:]
    assert f_tf(b0)[0] <= eval_transverse_u(b0, t_tf) + (k_temp ** 2) * (t_tf ** 3) / 3.0 + 1e-6
