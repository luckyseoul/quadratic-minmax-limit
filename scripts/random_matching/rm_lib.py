"""Random-matching Hadamard ensemble: exact first-moment recursion over image types.

Ensemble.  H_1 = [1];  H_{2N} = [[A, P B], [A, -P B]]  with A, B independent copies of H_N and
P a uniform N x N permutation matrix.  Every H_N is Hadamard (H H^T = N I).

For y = (y0, y1):  H_{2N} y = (a + P b, a - P b),  a = A y0,  b = B y1,  and
{|s + t|, |s - t|} = {|s| + |t|, ||s| - |t||}.  So the multiset of |entries| of H_{2N} y (its "type")
depends only on the types of a and b and on which magnitudes P matches.  For fixed types with
value counts r_i (of a) and c_j (of b), the matched-pair table T = (t_ij) has probability

    P(T) = prod r_i! prod c_j! / (N! prod t_ij!)

under a uniform permutation.  Hence, with X_N(tau) = E #{y in {+-1}^N : type(H_N y) = tau},

    X_{2N}(tau) = sum_{alpha, beta} X_N(alpha) X_N(beta) sum_{T : margins alpha, beta, type(T) = tau} P(T)

exactly.  All arithmetic below is in exact rationals.
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import comb, factorial

import numpy as np

Type = tuple  # tuple of (value, count) pairs, sorted by value


# --------------------------------------------------------------------------- exact recursion

def tables(ra, cb, allowed):
    """Yield every non-negative integer table with row sums ra, column sums cb, zero outside `allowed`."""
    R, C = len(ra), len(cb)
    cur = [[0] * C for _ in range(R)]
    col = list(cb)

    def fill_row(i, j, left):
        if j == C:
            if left == 0:
                yield
            return
        if not allowed[i][j]:
            yield from fill_row(i, j + 1, left)
            return
        cap_after = sum(col[k] for k in range(j + 1, C) if allowed[i][k])
        lo = max(0, left - cap_after)
        hi = min(left, col[j])
        for t in range(lo, hi + 1):
            cur[i][j] = t
            col[j] -= t
            yield from fill_row(i, j + 1, left - t)
            col[j] += t
        cur[i][j] = 0

    def rows(i):
        if i == R:
            if all(c == 0 for c in col):
                yield [r[:] for r in cur]
            return
        for _ in fill_row(i, 0, ra[i]):
            yield from rows(i + 1)

    yield from rows(0)


def step(X: dict, N: int, keep=None) -> dict:
    """One doubling step N -> 2N of the exact first-moment recursion.

    keep(v) -> bool, if given, discards every table that produces a parent magnitude v with keep(v) False
    (used to follow only the ancestors of a prescribed type)."""
    fact = [factorial(i) for i in range(N + 1)]
    out = defaultdict(Fraction)
    items = list(X.items())
    for ta, xa in items:
        va = [v for v, _ in ta]; ra = [c for _, c in ta]
        for tb, xb in items:
            vb = [v for v, _ in tb]; cb = [c for _, c in tb]
            allowed = [[keep is None or (keep(a + b) and keep(abs(a - b))) for b in vb] for a in va]
            if any(not any(r) for r in allowed) or any(not any(allowed[i][j] for i in range(len(va)))
                                                       for j in range(len(vb))):
                continue
            num0 = 1
            for c in ra + cb:
                num0 *= fact[c]
            w = xa * xb
            for T in tables(ra, cb, allowed):
                den = fact[N]
                typ = defaultdict(int)
                for i, a in enumerate(va):
                    for j, b in enumerate(vb):
                        t = T[i][j]
                        if t:
                            den *= fact[t]
                            typ[a + b] += t
                            typ[abs(a - b)] += t
                out[tuple(sorted(typ.items()))] += w * Fraction(num0, den)
    return dict(out)


def full_tables(upto: int = 32) -> dict:
    """Exact X_N for N = 1, 2, 4, ..., upto (all types).  Checks sum_tau X_N(tau) = 2^N."""
    X = {((1, 1),): Fraction(2)}
    res = {1: X}
    N = 1
    while N < upto:
        X = step(X, N)
        N *= 2
        assert sum(X.values()) == 2 ** N
        res[N] = X
    return res


def flat_type(N: int) -> Type:
    s = int(round(N ** 0.5))
    assert s * s == N
    return ((s, N),)


def half_flat_type(N: int) -> Type:
    s = int(round((2 * N) ** 0.5))
    assert s * s == 2 * N
    return ((0, N // 2), (s, N // 2))


def chain_flat(k: int, base: dict | None = None, log=None) -> dict:
    """Exact E #{y : H_N y flat} for N = 4^k, following only ancestors of the flat type.

    Returns {N: X restricted at N} for every order from 32 up to 4^k.  A magnitude at order N_t / 2^j
    (j >= 1) of an ancestor of the flat type is a multiple of c / 2^(j-1), c = 2^k, and is at most c."""
    Nt = 4 ** k
    c = 2 ** k
    base = full_tables(32) if base is None else base
    if Nt <= 32:
        return {Nt: {flat_type(Nt): base[Nt].get(flat_type(Nt), Fraction(0))}}
    N = 32
    X = base[32]
    out = {}
    while N < Nt:
        j = (Nt // (2 * N)).bit_length() - 1   # 2N = Nt / 2^j
        if j == 0:
            keep = (lambda v, c=c: v == c)
        else:
            unit = c >> (j - 1)
            keep = (lambda v, unit=unit, c=c: v % unit == 0 and v <= c)
        X = step(X, N, keep=keep)
        N *= 2
        out[N] = X
        if log:
            log(f"order {N}: {len(X)} ancestor types")
    return out


# --------------------------------------------------------------------------- sampling and brute force

def sample(N: int, rng) -> np.ndarray:
    if N == 1:
        return np.array([[1]], dtype=np.int64)
    A = sample(N // 2, rng)
    B = sample(N // 2, rng)
    PB = B[rng.permutation(N // 2)]
    return np.block([[A, PB], [A, -PB]])


def cube(N: int) -> np.ndarray:
    return np.array(list(product((1, -1), repeat=N)), dtype=np.int64)


def type_histogram(H: np.ndarray, Y: np.ndarray | None = None) -> dict:
    """Exact histogram of image types {type(H y) : y in {+-1}^N} for one matrix."""
    N = H.shape[0]
    Y = cube(N) if Y is None else Y
    V = np.abs(Y @ H.T)
    V.sort(axis=1)
    keys, counts = np.unique(V, axis=0, return_counts=True)
    out = defaultdict(int)
    for k, cnt in zip(keys, counts):
        vals, mult = np.unique(k, return_counts=True)
        out[tuple(zip(vals.tolist(), mult.tolist()))] += int(cnt)
    return dict(out)


def all_matrices(N: int):
    """Every matrix of the ensemble at order N with its probability (exhaustive; N <= 8)."""
    if N == 1:
        return [(np.array([[1]], dtype=np.int64), Fraction(1))]
    sub = all_matrices(N // 2)
    perms = list(permutations(range(N // 2)))
    out = []
    for A, pa in sub:
        for B, pb in sub:
            for p in perms:
                PB = B[list(p)]
                out.append((np.block([[A, PB], [A, -PB]]), pa * pb / len(perms)))
    return out


def exact_by_enumeration(N: int) -> dict:
    Y = cube(N)
    acc = defaultdict(Fraction)
    for H, p in all_matrices(N):
        for t, cnt in type_histogram(H, Y).items():
            acc[t] += p * cnt
    return dict(acc)


# --------------------------------------------------------------------------- symmetric quadrupling gadget

def quad(A: np.ndarray, D: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Q(A, D, B) = [[A, A, B, B], [A, A, -B, -B], [B^T, -B^T, D, -D], [B^T, -B^T, -D, D]]."""
    return np.block([[A, A, B, B], [A, A, -B, -B], [B.T, -B.T, D, -D], [B.T, -B.T, -D, D]])


def quad_form_identity_holds(A, D, B) -> bool:
    """x^T Q x = 4 [p^T A p + s'^T D s' + 2 p'^T B s] for every x in {+-1}^{4q} (exhaustive)."""
    q = A.shape[0]
    M = quad(A, D, B)
    X = cube(4 * q)
    lhs = np.einsum("ij,jk,ik->i", X, M, X)
    x1, x2, x3, x4 = X[:, :q], X[:, q:2 * q], X[:, 2 * q:3 * q], X[:, 3 * q:]
    p, pp = (x1 + x2) // 2, (x1 - x2) // 2
    s, sp = (x3 + x4) // 2, (x3 - x4) // 2
    rhs = 4 * (np.einsum("ij,jk,ik->i", p, A, p) + np.einsum("ij,jk,ik->i", sp, D, sp)
               + 2 * np.einsum("ij,jk,ik->i", pp, B, s))
    return bool(np.array_equal(lhs, rhs))


def sylvester(k: int) -> np.ndarray:
    H = np.array([[1]], dtype=np.int64)
    for _ in range(k):
        H = np.block([[H, H], [H, -H]])
    return H


# --------------------------------------------------------------------------- one-level identity

def one_level_defect(alpha: np.ndarray, beta: np.ndarray) -> tuple[float, float]:
    """Both sides of  sum[(M - sqrt2)^2 + m^2] = 4N - 2 sqrt2 sum M  (needs sum alpha^2 + sum beta^2 = 2N)."""
    M = np.maximum(alpha, beta)
    m = np.minimum(alpha, beta)
    N = len(alpha)
    return float(((M - np.sqrt(2)) ** 2 + m ** 2).sum()), float(4 * N - 2 * np.sqrt(2) * M.sum())
