"""Numerical diagnostics for the transverse field deletion comparison.

Run from the repository root with single-threaded BLAS. The stored hard
classes restrict the possible optima when the variation loss is < 2.
Neither the eigensolves nor the scalar minimization are interval checks.
"""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from itertools import product
import json
from multiprocessing import get_context
import os
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar, brentq


GAMES = Path("evidence/deletion_game_20261215/exact")
SCALES = (12, 40, 100)


def matrix(rows):
    n = len(rows)
    A = np.array([[1 - 2 * ((r >> j) & 1) for j in range(n)] for r in rows])
    np.fill_diagonal(A, 0)
    assert np.array_equal(A, A.T)
    return A


@cache
def cube(n, parity):
    """parity=0 for all spins, +1 or -1 for parity under global reversal."""
    size = 2 ** (n - int(bool(parity)))
    x = np.array(list(product([-1, 1], repeat=n)), dtype=float)[:size]
    moves = np.zeros((size, size))
    I = np.arange(size)
    for j in range(n):
        dest = I ^ (1 << j)
        flip = dest >= size
        dest[flip] ^= (1 << n) - 1
        moves[I, dest] += np.where(flip, parity, 1)
    return x, moves


def system(A, temp, s, parity=1):
    x, moves = cube(len(A), parity)
    score = 0.5 * s * (x * (x @ A)).sum(axis=1)
    H = temp * moves
    H.flat[::len(x) + 1] += score - temp * len(A)
    return H


def top(H, vector=False):
    res = eigh(H, subset_by_index=[len(H) - 1] * 2, eigvals_only=not vector,
               check_finite=False)
    if vector:
        values, vectors = res
        f = abs(vectors[:, 0])
        value = float(values[0])
        assert np.linalg.norm(H @ f - value * f) < 1e-8
        return value, f
    return float(res[0])


def full_value(A, temp):
    return max(top(system(A, temp, s)) for s in (-1, 1))


def solve_board(arg):
    n, K, idx, rows = arg
    A = matrix(rows)

    def cost(T):
        return full_value(A, T) + K**2 * T**3 / 3

    answer = minimize_scalar(cost, method="bounded", bounds=(0.0, np.sqrt(n) / K),
                             options={"xatol": 1e-10})
    assert answer.success
    return n, K, idx, float(answer.fun), float(answer.x)


def one_row(A, i, temp, target, whole):
    keep = np.arange(len(A)) != i
    B = A[keep][:, keep]
    x, moves = cube(len(B), 1)
    fields = x @ A[i, keep]
    # Use both orientations, charging their exact difference on the minor.
    results = []
    for s in (-1, 1):
        u, f = top(system(B, temp, s), True)
        v = (fields * f) @ (fields * f)
        ell = f @ moves @ f
        diag = temp * (1 + ell / v)
        moment = v / (np.hypot(diag, np.sqrt(v)) + diag)
        odd = system(B, temp, s, -1)
        vec = fields * f
        assert abs(vec @ (u * vec - odd @ vec) - 2 * temp * ell) < 1e-9
        vals, basis = eigh(odd)
        weights = (basis.T @ vec) ** 2

        def scalar(p):
            return p - np.sum(weights / (u + p + 2 * temp - vals))

        projected = brentq(scalar, 0.0, float(len(A)))
        assert projected >= moment - 1e-9
        results.append([u, u + moment, u + projected, v, ell])
    sub, pair, projected = np.max(results, axis=0)[:3]
    assert whole >= projected - 1e-8
    j = np.argmax(np.array(results)[:, 0])
    return dict(row=i, exact_change=float(whole - sub), target=float(target),
                moment_lower=float(pair - sub), projected_lower=float(projected - sub),
                v_at_best_orientation=float(results[j][3]), overlap=float(results[j][4]))


def row_job(arg):
    rows, i, T, target, u = arg
    return one_row(matrix(rows), i, T, target, u)


def run(workers):
    assert 1 <= workers <= len(os.sched_getaffinity(0))
    jobs, inputs, games = [], {}, {}
    for n in range(4, 11):
        path = GAMES / f"games_{n}.json"
        raw = path.read_bytes()
        inputs[str(path)] = sha256(raw).hexdigest()
        data = json.loads(raw)
        exact = data["rates"][0]
        assert data["n"] == n and exact["den"] == 1 and exact["q"] == [0, 1]
        scores = {g["clean_score"] for g in exact["games"]}
        assert scores == {exact["min"]}
        for K in SCALES:
            assert 2 * n**1.5 / (3 * K) < 2
            for g in exact["games"]:
                games[n, g["idx"]] = g["masks"]
                jobs.append((n, K, g["idx"], g["masks"]))

    table = []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("fork")) as pool:
        solved = list(pool.map(solve_board, jobs, chunksize=1))
        row_jobs = []
        for n, K in product(range(4, 11), SCALES):
            values = sorted((cost, idx, T) for m, L, idx, cost, T in solved if (m, L) == (n, K))
            best, idx, temp = values[0]
            tied = [(idx, t) for v, idx, t in values if v < best + 1e-7]
            target = 1.5 * best / n
            val = best - K**2 * temp**3 / 3
            table.append(dict(n=n, K=K, minimum=best, temp=temp, target=target,
                              chosen=idx, candidates=values, ties=[p[0] for p in tied]))
            row_jobs.extend((games[n, idx], i, temp, target, val) for i in range(n))
        rows_out = iter(pool.map(row_job, row_jobs, chunksize=1))
        for item in table:
            rows = [next(rows_out) for _ in range(item["n"])]
            item["rows"] = rows
            for label in ("moment_lower", "projected_lower", "exact_change"):
                item[label] = max(row[label] for row in rows)
    return dict(inputs=inputs, computation="floating point, one selected class per order and K",
                convergence_proved=False, workers=workers, table=table)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    record = run(args.workers)
    with args.out.open("x") as f:
        json.dump(record, f, indent=2, sort_keys=True)
        f.write("\n")
    for row in record["table"]:
        names = ("target", "moment_lower", "projected_lower", "exact_change")
        print(row["n"], row["K"], row["chosen"], *(round(row[j], 6) for j in names))
