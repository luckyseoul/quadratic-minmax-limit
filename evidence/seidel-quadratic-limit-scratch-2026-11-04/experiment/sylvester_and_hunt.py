#!/usr/bin/env python3
"""Legacy finite Sylvester/candidate diagnostic; importing never starts a hunt."""

from __future__ import annotations
import argparse
from functools import lru_cache
import numpy as np
from experiment.output import new_run_directory, write_new_json


def sylvester(k):
    if not isinstance(k, int) or k < 0:
        raise ValueError("need a nonnegative integer level")
    h = np.array([[1]], dtype=np.int8)
    for _ in range(k):
        h = np.block([[h, h], [h, -h]]).astype(np.int8)
    return h


@lru_cache(maxsize=4)
def _spins(n):
    masks = np.arange(1 << (n-1))
    x = np.ones((len(masks), n), dtype=np.int64)
    for i in range(1, n):
        x[:, i] = np.where(masks & (1 << (i-1)), -1, 1)
    return x


def phi_matrix(a, *, max_states=1 << 15):
    a = np.asarray(a)
    if a.ndim != 2:
        raise ValueError("expected a symmetric complete integral signing")
    n = len(a)
    if (a.ndim != 2 or a.shape != (n, n) or n < 2
            or a.dtype.kind not in "iu" or np.any(np.diag(a))
            or not np.array_equal(a, a.T)
            or not np.all(np.isin(a[~np.eye(n, dtype=bool)], (-1, 1)))):
        raise ValueError("expected a symmetric complete integral signing")
    if 1 << (n-1) > max_states:
        raise ValueError("projective state budget exceeded")
    wide = a.astype(np.int64)
    x = _spins(n)
    scores = np.sum((x @ wide)*x, axis=1, dtype=np.int64)//2
    return int(np.max(np.abs(scores)))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=0, help="Opt-in random search trials")
    parser.add_argument("--passes", type=int, default=6)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--output-dir")
    args = parser.parse_args(argv)
    if min(args.trials, args.passes) < 0:
        parser.error("search budgets must be nonnegative")
    output = new_run_directory(args.output_dir, label="sylvester-finite")
    n = 16
    a = sylvester(4)
    np.fill_diagonal(a, 0)
    source_phi = phi_matrix(a)
    best, best_matrix = None, None
    rng = np.random.default_rng(args.seed)
    edges = [(u, v) for u in range(n) for v in range(u+1, n)]
    # Full candidate evaluation; this loop is only entered by an explicit budget.
    for _ in range(args.trials):
        candidate = np.zeros((n, n), dtype=np.int8)
        for i in range(n):
            for j in range(i+1, n):
                candidate[i, j] = candidate[j, i] = rng.choice((-1, 1))
        current = phi_matrix(candidate)
        for _ in range(args.passes):
            improved = False
            for edge in rng.permutation(n*(n-1)//2):
                i, j = edges[int(edge)]
                candidate[i, j] *= -1
                candidate[j, i] *= -1
                value = phi_matrix(candidate)
                if value < current:
                    current, improved = value, True
                else:
                    candidate[i, j] *= -1
                    candidate[j, i] *= -1
            if not improved:
                break
        if best is None or current < best:
            best, best_matrix = current, candidate.copy()
    write_new_json(output/"experiment5_sylvester_hunt.json", {
        "sylvester_phi": source_phi, "random_greedy_best": best,
        "candidate_matrix": None if best_matrix is None else best_matrix.tolist(),
        "target_28": best is not None and best <= 28,
        "trials": args.trials, "seed": args.seed,
        "scope": "finite candidate norms only; m_16 and convergence unresolved",
    })
    print(output)


if __name__ == "__main__":
    main()
