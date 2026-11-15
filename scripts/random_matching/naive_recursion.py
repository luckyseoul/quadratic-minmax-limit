"""Observation 6: witnesses that the naive symmetric recursion S_2N = [[S_N, H_N], [H_N^T, S'_N]] has alpha > 1/2.

Each value is an explicit state x, re-evaluated here in exact integers, so it is a certified LOWER bound on
Phi for that sampled matrix (not a maximum).  Requires `gcc -O3 -o sa sa.c -lm` in this directory.
Writes evidence/random_matching_20261115/naive_recursion.json.
"""
import json, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rm_lib import sample

OUT = os.path.join(HERE, "..", "..", "evidence", "random_matching_20261115")
rng = np.random.default_rng(11)


def sym_recursion(m):
    if m == 1:
        return np.zeros((1, 1), dtype=np.int64)
    H = sample(m // 2, rng)
    return np.block([[sym_recursion(m // 2), H], [H.T, sym_recursion(m // 2)]])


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
    best = 0
    for line in out:
        v = [int(t) for t in line.split()]
        x = np.array(v[1:], dtype=np.int64)
        Q = int(x @ S @ x) // 2                      # exact; zero diagonal
        assert abs(Q) == v[0]
        best = max(best, abs(Q))
    return best


rows = []
for n in (64, 128, 256):
    for s in range(3):
        S = sym_recursion(n)
        assert np.array_equal(S, S.T) and (np.abs(S) + np.eye(n, dtype=np.int64) == 1).all()
        w = witness(S, s)
        rows.append({"family": "naive symmetric recursion", "n": n, "sample": s, "Phi_lower": w,
                     "alpha_lower": round(w / n ** 1.5, 4)})
        print(rows[-1], flush=True)
    for s in range(2):
        A = np.triu(rng.choice([-1, 1], size=(n, n)), 1); A = A + A.T
        w = witness(A, s)
        rows.append({"family": "uniform random signing", "n": n, "sample": s, "Phi_lower": w,
                     "alpha_lower": round(w / n ** 1.5, 4)})
        print(rows[-1], flush=True)
w = witness(paley(61), 1)
rows.append({"family": "Paley C62 (exact value 229 on file)", "n": 62, "Phi_lower": w, "alpha_lower": round(w / 62 ** 1.5, 4)})
print(rows[-1])
os.makedirs(OUT, exist_ok=True)
json.dump({"note": "lower bounds from explicit states (annealing, 30 restarts x 400 sweeps per sign)", "rows": rows},
          open(os.path.join(OUT, "naive_recursion.json"), "w"), indent=1)
