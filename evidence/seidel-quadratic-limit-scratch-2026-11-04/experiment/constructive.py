"""Candidate search using uncertified lower estimates of each candidate's norm.

A greedy inner maximization cannot certify an upper bound on m_n. Each
result therefore retains the actual matrix and labels the observed score.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


def _score_from_matrix(a: np.ndarray, x: np.ndarray) -> int:
    # Promote BEFORE multiplication: int8 matrix products silently wrap.
    wide_a = np.asarray(a, dtype=np.int64)
    wide_x = np.asarray(x, dtype=np.int64)
    return int(wide_x @ wide_a @ wide_x) // 2


def maximize_abs_score(a, rng, n_restarts=32, max_passes=40) -> int:
    """Observed score <= Phi(a); this is not an exhaustive norm evaluation."""
    a = np.asarray(a)
    if (a.ndim != 2 or a.shape[0] != a.shape[1] or a.shape[0] < 2
            or a.dtype.kind not in "iu" or np.any(np.diag(a))
            or not np.array_equal(a, a.T)
            or not np.all(np.isin(a[~np.eye(len(a), dtype=bool)], (-1, 1)))):
        raise ValueError("expected a complete symmetric integral signing")
    if n_restarts < 1 or max_passes < 0:
        raise ValueError("need positive restarts and nonnegative passes")
    a = a.astype(np.int64)
    n, best = len(a), 0
    for _ in range(n_restarts):
        x = rng.choice(np.array([-1, 1], dtype=np.int64), size=n)
        if x[-1] == -1:
            x = -x
        cur = abs(_score_from_matrix(a, x))
        for _ in range(max_passes):
            improved = False
            for i in rng.permutation(n - 1):
                x[i] = -x[i]
                value = abs(_score_from_matrix(a, x))
                if value > cur:
                    cur, improved = value, True
                else:
                    x[i] = -x[i]
            if not improved:
                break
        best = max(best, cur)
    return int(best)


def random_seidel_matrix(n, rng):
    if n < 2:
        raise ValueError("need order at least two")
    a = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            a[i, j] = a[j, i] = rng.choice([-1, 1])
    return a


def flip_edge(a, i, j):
    a[i, j] *= -1
    a[j, i] *= -1


@dataclass
class ConstructiveResult:
    n: int
    estimated_phi: int
    normalized_estimate: float
    method: str
    seed: int
    evals: int
    candidate_matrix: list[list[int]]
    scope: str = "heuristic_lower_estimate_of_candidate_norm; no bound on m_n"


def local_search_candidate(n, seed=0, n_outer=200, n_restarts=16, temperature0=2.0):
    """Return a matrix and its observed inner score, without a norm certificate."""
    if n_outer < 0 or n_restarts < 1 or temperature0 < 0:
        raise ValueError("invalid search budget")
    rng = np.random.default_rng(seed)
    a = random_seidel_matrix(n, rng)
    cur = maximize_abs_score(a, rng, n_restarts=n_restarts)
    best_a, best, evals = a.copy(), cur, 1
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for t in range(1, n_outer + 1):
        temperature = temperature0 * (1 - t / (n_outer + 1))
        i, j = pairs[int(rng.integers(len(pairs)))]
        flip_edge(a, i, j)
        value = maximize_abs_score(a, rng, n_restarts=max(4, n_restarts // 2))
        evals += 1
        delta = value - cur
        if delta <= 0 or rng.random() < math.exp(-delta / max(temperature, 1e-9)):
            cur = value
            if value < best:
                best, best_a = value, a.copy()
        else:
            flip_edge(a, i, j)
    final = maximize_abs_score(best_a, rng, n_restarts=max(64, 4*n_restarts), max_passes=80)
    estimate = max(best, final)
    return ConstructiveResult(n, estimate, estimate/n**1.5, "sa_edges+greedy_spins",
                              seed, evals+1, best_a.tolist())


def residue_pattern_candidate(n, seed=0):
    """Symmetrize an upper-triangle residue pattern; no conference claim."""
    if n % 4 != 3 or not _is_prime(n):
        return None
    residues = {pow(k, 2, n) for k in range(1, n)}
    a = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            a[i, j] = a[j, i] = 1 if (j-i) % n in residues else -1
    estimate = maximize_abs_score(a, np.random.default_rng(seed), n_restarts=128, max_passes=100)
    return ConstructiveResult(n, estimate, estimate/n**1.5,
                              "symmetrized_residue_pattern", seed, 1, a.tolist())


def _is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % d for d in range(3, math.isqrt(n)+1, 2))
