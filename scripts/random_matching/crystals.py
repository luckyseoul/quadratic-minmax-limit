"""Exact first moments of crystals (flat images) and half-flat images in the random-matching ensemble.

    python3 crystals.py [K]      # K = 4 (default) reaches order 256; K = 5 tries order 1024

Writes evidence/random_matching_20261115/exact_counts.json.
"""
import json, math, os, sys, time
from fractions import Fraction
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rm_lib import full_tables, chain_flat, flat_type, half_flat_type

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "evidence", "random_matching_20261115")

# Sylvester comparison: y with H y flat  <=>  y = (-1)^f with f bent.  Bent-function counts in 2, 4, 6, 8
# variables (Rothaus; Preneel; Langevin-Leander 2011, DOI 10.1007/s10623-010-9455-z).
BENT = {4: 8, 16: 896, 64: 5425430528, 256: 99270589265934370305785861242880}


def rec(x: Fraction) -> dict:
    x = Fraction(x)
    return {"exact": f"{x.numerator}/{x.denominator}" if x.denominator != 1 else str(x.numerator),
            "float": float(x), "log2": math.log2(x) if x > 0 else None}


def main(K: int = 4):
    t0 = time.time()
    res = full_tables(32)
    out = {"ensemble": "H_1=[1], H_2N=[[A,PB],[A,-PB]], A,B iid, P uniform permutation",
           "quantity": "X_N(tau) = E #{y in {+-1}^N : multiset of |entries| of H_N y equals tau}",
           "checks": {f"sum_tau X_{N}(tau) == 2^{N}": True for N in res},
           "full_tables": {str(N): {str(list(t)): rec(x) for t, x in sorted(res[N].items())} for N in (2, 4, 8, 16)},
           "num_types_order_32": len(res[32])}
    flat = {"4": rec(res[4][flat_type(4)]), "16": rec(res[16][flat_type(16)])}
    half = {"8": rec(res[8][half_flat_type(8)]), "32": rec(res[32][half_flat_type(32)])}
    chains = {}
    for k in range(3, K + 1):
        t1 = time.time()
        ch = chain_flat(k, base=res, log=lambda s: print("   ", s, f"[{time.time()-t0:.0f}s]", flush=True))
        Nt = 4 ** k
        flat[str(Nt)] = rec(ch[Nt][flat_type(Nt)])
        hf = (ch[Nt // 2] if Nt // 2 in ch else res[Nt // 2])[half_flat_type(Nt // 2)]
        half[str(Nt // 2)] = rec(hf)
        assert ch[Nt][flat_type(Nt)] == hf ** 2 / comb(Nt // 2, Nt // 4)
        chains[str(Nt)] = {"seconds": round(time.time() - t1, 1),
                           "ancestor_types_per_order": {str(N): len(X) for N, X in sorted(ch.items())}}
        print(f"N = {Nt}: E #crystals = {float(ch[Nt][flat_type(Nt)]):.6e}", flush=True)
    out["expected_crystals"] = flat
    out["expected_half_flat"] = half
    out["identity_checked"] = "X_{4M}(flat) = X_{2M}(half-flat)^2 / C(2M, M)  (exact, every chain)"
    out["chains"] = chains
    out["sylvester_bent_counts"] = {str(N): {"count": str(v), "log2": math.log2(v)} for N, v in BENT.items()}
    out["markov"] = {str(N): f"P(max_(x,y) x^T H_N y = N^(3/2)) <= {flat[str(N)]['float']:.4e}" for N in map(int, flat)}
    out["seconds"] = round(time.time() - t0, 1)
    os.makedirs(OUT, exist_ok=True)
    name = "exact_counts.json" if K == 4 else f"exact_counts_K{K}.json"
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({"expected_crystals": {k: v["float"] for k, v in flat.items()},
                      "expected_half_flat": {k: v["float"] for k, v in half.items()}}, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
