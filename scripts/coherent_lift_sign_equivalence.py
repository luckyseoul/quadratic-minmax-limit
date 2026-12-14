#!/usr/bin/env python3
"""Find and exactly verify a signed self-complementarity certificate.

S B S^T=-B implies diag(S,S) K_+(B) diag(S,S)^T=-K_-(B),
so the two coherent lifts have equal Boolean norms. No cube scan is used.
NetworkX is needed for discovery only, not for verification.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def read_matrix(path):
    rows = [list(map(int, line.split())) for line in path.read_text().splitlines()
            if line.strip()]
    n = len(rows)
    if n < 2 or any(len(row) != n for row in rows):
        raise ValueError("expected square matrix")
    if any(rows[i][j] not in ((0,) if i == j else (-1, 1))
           or rows[i][j] != rows[j][i] for i in range(n) for j in range(n)):
        raise ValueError("expected symmetric zero-diagonal signing")
    return rows


def verify(B, permutation, signs):
    n = len(B)
    return (sorted(permutation) == list(range(n)) and len(signs) == n
            and all(type(s) is int and s in (-1, 1) for s in signs)
            and all(signs[i] * signs[j] * B[permutation[i]][permutation[j]]
                    == -B[i][j] for i in range(n) for j in range(n)))


def discover(B):
    import networkx as nx
    n = len(B)
    target_signs = [1] + [-B[0][j] for j in range(1, n)]
    target = nx.Graph()
    target.add_nodes_from(range(1, n))
    target.add_edges_from((i, j) for i in range(1, n) for j in range(i + 1, n)
                          if -target_signs[i] * B[i][j] * target_signs[j] == 1)
    for vertex in range(n):
        order = [vertex] + [j for j in range(n) if j != vertex]
        source_signs = [1] + [B[vertex][j] for j in order[1:]]
        source = nx.Graph()
        source.add_nodes_from(range(1, n))
        source.add_edges_from((i, j) for i in range(1, n) for j in range(i + 1, n)
                              if source_signs[i] * B[order[i]][order[j]] * source_signs[j] == 1)
        matcher = nx.algorithms.isomorphism.GraphMatcher(source, target)
        if matcher.is_isomorphic():
            mapping = {0: 0, **matcher.mapping}
            inverse = {v: k for k, v in mapping.items()}
            perm = [order[inverse[i]] for i in range(n)]
            signs = [target_signs[i] * source_signs[inverse[i]] for i in range(n)]
            if not verify(B, perm, signs):
                raise AssertionError("graph mapping failed exact matrix identity")
            return perm, signs
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("refusing to overwrite certificate")
    B = read_matrix(args.matrix)
    result = discover(B)
    if result is None:
        raise SystemExit("no signed self-complementarity found")
    permutation, signs = result
    record = {
        "schema": "coherent_lift_sign_equivalence_v1",
        "matrix_sha256": hashlib.sha256(args.matrix.read_bytes()).hexdigest(),
        "n": len(B), "permutation": permutation, "signs": signs,
        "verified_identity": "S B S^T = -B",
        "conclusion": "Phi(K_plus(B)) = Phi(K_minus(B))",
        "cube_enumeration": False, "convergence_proved": False,
    }
    with args.output.open("x") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print(json.dumps(record, sort_keys=True))


if __name__ == "__main__":
    main()
