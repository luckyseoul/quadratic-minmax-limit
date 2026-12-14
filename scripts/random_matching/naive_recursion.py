"""Observation 6: finite spin witnesses for sampled signings in the naive symmetric recursion.

Each value is an explicit state x, re-evaluated here in exact integers, so it is a certified LOWER bound on
Phi for that sampled matrix (not a maximum).  Requires `gcc -O3 -o sa sa.c -lm` in this directory.
Writes a fresh naive_recursion.json including the inputs for each score.
"""
import os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rm_lib import sample
from matching_output import write_result


def sym_recursion(m, rng):
    if m == 1:
        return np.zeros((1, 1), dtype=np.int64)
    H = sample(m // 2, rng)
    return np.block([[sym_recursion(m // 2, rng), H], [H.T, sym_recursion(m // 2, rng)]])


def paley(q):
    sq = {(i * i) % q for i in range(1, q)}
    C = np.zeros((q + 1, q + 1), dtype=np.int64); C[0, 1:] = 1; C[1:, 0] = 1
    for i in range(q):
        for j in range(q):
            if i != j:
                C[i + 1, j + 1] = 1 if ((i - j) % q) in sq else -1
    return C


def witness(S, seed, R=30, SW=400):
    n = S.shape[0]
    out = subprocess.run([os.path.join(HERE, "sa"), str(n), str(R), str(SW), str(seed)],
                         input=" ".join(map(str, S.ravel().tolist())), capture_output=True, text=True,
                         check=True).stdout.strip().splitlines()
    if len(out) != 2:
        raise ValueError("expected one result for each orientation")
    results = []
    for sign, line in zip((1, -1), out):
        score, *spins = map(int, line.split())
        if len(spins) != n or not set(spins) <= {-1, 1}:
            raise ValueError("invalid spin vector")
        x = np.array(spins, dtype=np.int64)
        if int(x @ S @ x) != 2 * sign * score:
            raise ValueError("reported score disagrees with the original matrix")
        results.append((abs(score), spins))
    return max(results, key=lambda item: item[0])


def sample_record(S, family, seed):
    n = len(S)
    if not np.array_equal(S, S.T) or not (np.abs(S) + np.eye(n, dtype=np.int64) == 1).all():
        raise ValueError("expected a symmetric zero-diagonal signing")
    score, spins = witness(S, seed)
    return {"family": family, "n": n, "sample": seed, "Phi_lower": score,
            "alpha_lower": round(score / n ** 1.5, 4),
            "witness_x": "".join("+" if v > 0 else "-" for v in spins),
            "upper_triangle": "".join("+" if v > 0 else "-" for v in S[np.triu_indices(n, k=1)])}


def main():
    rng = np.random.default_rng(11)
    rows = []
    for n in (64, 128, 256):
        for s in range(3):
            rows.append(sample_record(sym_recursion(n, rng), "naive symmetric recursion", s))
        for s in range(2):
            A = np.triu(rng.choice([-1, 1], size=(n, n)), 1)
            rows.append(sample_record(A + A.T, "uniform random signing", s))
    rows.append(sample_record(paley(61), "Paley C62 (exact value 229 on file)", 1))
    for row in rows:
        print({k: v for k, v in row.items() if k not in {"witness_x", "upper_triangle"}})
    write_result("naive_recursion.json", {
        "seed": 11,
        "note": "Sample-specific lower bounds only, 30 restarts x 400 sweeps per sign. "
                "Upper triangle in row-major order, diagonal omitted.",
        "rows": rows,
    })


if __name__ == "__main__":
    main()
