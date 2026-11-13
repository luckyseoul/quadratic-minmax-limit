#!/usr/bin/env python3
"""Opt-in finite candidate hunt with exact candidate scoring; no minimum proof."""

from __future__ import annotations
import argparse
from functools import lru_cache
import json
from pathlib import Path
import time
import numpy as np
from experiment.output import new_run_directory, write_new_json

N = 16
PROJ = 1 << (N-1)
EDGES = [(i, j) for i in range(N) for j in range(i+1, N)]
E = len(EDGES)


@lru_cache(maxsize=1)
def _products():
    x = np.ones((PROJ, N), dtype=np.int8)
    masks = np.arange(PROJ)
    for i in range(1, N):
        x[:, i] = np.where(masks & (1 << (i-1)), -1, 1)
    return np.ascontiguousarray(np.array([x[:, i]*x[:, j] for i, j in EDGES]).T)


def scores_from_edges(edges):
    edges = np.asarray(edges)
    if edges.shape != (E,) or edges.dtype.kind not in "iu" or not np.all(np.isin(edges, (-1, 1))):
        raise ValueError("expected 120 integral edge signs")
    return _products() @ edges.astype(np.int32)


def phi_from_scores(scores):
    return int(np.max(np.abs(scores)))


def flip(edges, scores, edge):
    old = int(edges[edge])
    edges[edge] = -old
    scores -= 2*old*_products()[:, edge].astype(np.int32)


def greedy(edges, scores, rng, deadline=None):
    current = phi_from_scores(scores)
    while True:
        improved = False
        for edge in rng.permutation(E):
            if deadline is not None and time.monotonic() >= deadline:
                return current
            flip(edges, scores, int(edge))
            value = phi_from_scores(scores)
            if value < current:
                current, improved = value, True
                if current <= 28:
                    return current
            else:
                flip(edges, scores, int(edge))
        if not improved:
            return current


def load_witness(path):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    a = np.asarray(data["A"])
    if (a.shape != (N, N) or a.dtype.kind not in "iu"
            or np.any(np.diag(a)) or not np.array_equal(a, a.T)
            or not np.all(np.isin(a[~np.eye(N, dtype=bool)], (-1, 1)))):
        raise ValueError("witness must be an integral order-16 complete signing")
    return np.array([a[i, j] for i, j in EDGES], dtype=np.int8)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--witness", type=Path, required=True)
    parser.add_argument("--seconds", type=float, default=0, help="Opt-in total search seconds")
    parser.add_argument("--trials", type=int, default=0)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--output-dir")
    args = parser.parse_args(argv)
    if not np.isfinite(args.seconds) or args.seconds < 0 or args.trials < 0:
        parser.error("budgets must be nonnegative")
    witness = load_witness(args.witness)
    scores = scores_from_edges(witness)
    if phi_from_scores(scores) != 30:
        parser.error("the supplied seed does not have the expected norm 30")
    output = new_run_directory(args.output_dir, label="order16-numpy")
    rng = np.random.default_rng(args.seed)
    best, best_edges, evaluations = 30, witness.copy(), 1
    started = time.monotonic()
    for trial in range(args.trials):
        if time.monotonic()-started >= args.seconds:
            break
        edges = best_edges.copy() if trial % 5 == 0 else rng.choice(
            np.array([-1, 1], dtype=np.int8), size=E)
        if trial % 5 == 0:
            edges[rng.choice(E, size=int(rng.integers(2, 15)), replace=False)] *= -1
        value = greedy(edges, scores_from_edges(edges), rng, started+args.seconds)
        evaluations += 1
        if value < best:
            best, best_edges = value, edges.copy()
        if best <= 28:
            break
    edges = best_edges.copy()
    scores = scores_from_edges(edges)
    current, temperature = phi_from_scores(scores), 5.0
    while time.monotonic()-started < args.seconds and best > 28:
        edge = int(rng.integers(E))
        flip(edges, scores, edge)
        value = phi_from_scores(scores)
        evaluations += 1
        delta = value-current
        if delta <= 0 or rng.random() < np.exp(-delta/max(temperature, 1e-9)):
            current = value
            if value < best:
                best, best_edges = value, edges.copy()
        else:
            flip(edges, scores, edge)
        temperature *= 0.99999
        if temperature < 0.03:
            temperature = 4.0
            edges = best_edges.copy()
            scores = scores_from_edges(edges)
            current = best
    a = np.zeros((N, N), dtype=np.int8)
    for value, (i, j) in zip(best_edges, EDGES):
        a[i, j] = a[j, i] = value
    write_new_json(output/"experiment5_numpy_hunt.json", {
        "best_Phi": best, "target_reached": best <= 28,
        "evals": evaluations, "seconds": time.monotonic()-started,
        "seed": args.seed, "A": a.tolist(),
        "scope": "exact norm of this candidate only; no lower bound on m_16",
        "convergence_proved": False,
    })
    print(output)


if __name__ == "__main__":
    main()
