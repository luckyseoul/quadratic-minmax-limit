"""Checks for the symmetric side of the 2026-11-15 note.

(1) Quadrupling identity  x^T Q(A,D,B) x = 4[p^T A p + s'^T D s' + 2 p'^T B s]  (exhaustive, random blocks).
(2) Q(A,D,B)^2 = 4q I when A, D are symmetric Hadamard and B is Hadamard; any row permutation of B allowed.
(3) Inheritance: crystals of A and D give a crystal of Q(A, D, P B) for every permutation P.
(4) Flatness is lost by the naive symmetric recursion S_2N = [[S_N, H_N], [H_N^T, S'_N]]
    (H_N random-matching Hadamard): lambda_max / sqrt(n-1) and the fourth spectral moment.

Writes a fresh symmetric_checks.json.
"""
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rm_lib import quad, quad_form_identity_holds, sylvester, sample, cube
from matching_output import write_result


def rand_sym(q, rng, diag=True):
    A = rng.choice([-1, 1], size=(q, q))
    A = np.triu(A, 1); A = A + A.T
    if diag:
        A += np.diag(rng.choice([-1, 1], size=q))
    return A


def sym_hadamard_with_crystal(k):
    """Symmetric Hadamard matrix of order 4^k with a +-1 vector in its top eigenspace (bent-function type)."""
    S = sylvester(2 * k)                       # order 4^k, symmetric, crystals = bent functions
    return S


def sym_recursion(n, rng):
    if n == 1:
        return np.zeros((1, 1), dtype=np.int64)
    S1 = sym_recursion(n // 2, rng); S2 = sym_recursion(n // 2, rng)
    H = sample(n // 2, rng)
    return np.block([[S1, H], [H.T, S2]])


def main():
    rng = np.random.default_rng(20261115)
    out = {}
    t0 = time.time()
    # (1)
    ok = []
    for q in (1, 2, 3):
        for _ in range(6):
            A, D = rand_sym(q, rng), rand_sym(q, rng)
            B = rng.choice([-1, 1], size=(q, q))
            ok.append(quad_form_identity_holds(A, D, B))
    out["quadrupling_identity_random_blocks"] = {"cases": len(ok), "all_hold": all(ok), "orders": "4q, q = 1, 2, 3, exhaustive cube"}

    # (2) and (3)
    res23 = []
    for k in (1, 2):
        A = sym_hadamard_with_crystal(k); D = -sym_hadamard_with_crystal(k)
        q = A.shape[0]
        # a crystal of A: x with x^T A x = q^{3/2}; of D likewise (search the cube, q <= 16)
        X = cube(q)
        vA = np.einsum("ij,jk,ik->i", X, A, X); vD = np.einsum("ij,jk,ik->i", X, D, X)
        top = int(round(q ** 1.5))
        pA = X[np.argmax(vA)]; sD = X[np.argmax(vD)]
        for trial in range(3):
            B = sample(q, rng)[rng.permutation(q)]
            M = quad(A, D, B)
            flat = bool(np.array_equal(M @ M, 4 * q * np.eye(4 * q, dtype=np.int64)))
            x = np.concatenate([pA, pA, sD, -sD])
            val = int(x @ M @ x)
            res23.append({"q": q, "A_crystal_value": int(vA.max()), "D_crystal_value": int(vD.max()),
                          "q^1.5": top, "M2_equals_4qI": flat, "lifted_value": val,
                          "lambda_max(M)*|x|^2": int(round(2 * np.sqrt(q) * 4 * q)),
                          "lifted_is_crystal": val == int(round(2 * np.sqrt(q) * 4 * q))})
    out["inheritance"] = res23

    # (4)
    rows = []
    for n in (64, 128, 256, 512, 1024, 2048):
        S = sym_recursion(n, rng)
        assert np.array_equal(S, S.T) and np.all(np.abs(S - np.diag(np.diag(S))) + np.eye(n, dtype=np.int64) == 1)
        ev = np.linalg.eigvalsh(S.astype(float)) / np.sqrt(n - 1)
        rows.append({"n": n, "lambda_max/sqrt(n-1)": round(float(ev.max()), 4),
                     "lambda_min/sqrt(n-1)": round(float(ev.min()), 4),
                     "fourth_moment": round(float((ev ** 4).mean()), 4)})
        print(rows[-1], flush=True)
    out["naive_symmetric_recursion_spectrum"] = {
        "rows": rows,
        "reference": "flat (conference) spectrum: lambda_max/sqrt(n-1) = 1, fourth moment 1; semicircle: 2 and 2",
    }
    out["seconds"] = round(time.time() - t0, 1)
    write_result("symmetric_checks.json", out)
    print(json.dumps({k: v for k, v in out.items() if k != "naive_symmetric_recursion_spectrum"}, indent=1))


if __name__ == "__main__":
    main()
