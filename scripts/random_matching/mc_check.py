"""Monte Carlo checks of the exact recursion on sampled matrices (brute force over the cube).

    python3 mc_check.py [M16] [M64]     # defaults 600 and 60

Order 16: full type histogram over all 2^16 vectors, averaged over M16 sampled matrices.
Order 32: number of y with half-flat image, via the order-16 halves (no 2^32 enumeration).
Order 64: number of y with flat image (crystals), by matching half-flat supports of the two order-32 halves.
Writes evidence/random_matching_20261115/monte_carlo.json.
"""
import json, os, sys, time
from collections import Counter, defaultdict
from math import comb
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rm_lib import sample, cube, type_histogram, full_tables, half_flat_type

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "evidence", "random_matching_20261115")
CUBE16 = cube(16)
BITS16 = (1 << np.arange(16)).astype(np.int64)


def structured_images16(H):
    """Images H y (order 16) with all |entries| in {0, 4, 8}: masks of the 4s, the 8s and the positive signs."""
    V = CUBE16 @ H.T
    A = np.abs(V)
    ok = ((A == 0) | (A == 4) | (A == 8)).all(axis=1)
    V, A = V[ok], A[ok]
    return (A == 4) @ BITS16, (A == 8) @ BITS16, (V > 0) @ BITS16


def half_flat_supports32(A0, PB0):
    """Supports (32-bit masks) of all half-flat images of [[A0, PB0], [A0, -PB0]], with multiplicity.

    Image entries are a_v + b_v and a_v - b_v.  Both lie in {0, +-8} iff {|a_v|,|b_v|} is {0,8}, {8,0}, {0,0}
    or {4,4}; in the last case the entry that is +-8 is the sum when a_v, b_v have equal signs."""
    a4, a8, asg = structured_images16(A0)
    b4, b8, bsg = structured_images16(PB0)
    groups = defaultdict(list)
    for i, k in enumerate(b4.tolist()):
        groups[k].append(i)
    groups = {k: np.array(v) for k, v in groups.items()}
    sup = []
    for i in range(len(a4)):
        g = groups.get(int(a4[i]))
        if g is None:
            continue
        sel = g[(b8[g] & a8[i]) == 0]
        if len(sel) == 0:
            continue
        m8 = b8[sel] | a8[i]
        diffsign = (asg[i] ^ bsg[sel]) & a4[i]
        lo = m8 | (a4[i] & ~diffsign)        # first half: a + b is +-8 where signs agree
        hi = m8 | diffsign                    # second half: a - b is +-8 where signs differ
        sup.append(lo | (hi << 16))
    return np.concatenate(sup) if sup else np.zeros(0, dtype=np.int64)


def permute_bits(masks, perm):
    out = np.zeros_like(masks)
    for i, p in enumerate(perm):
        out |= ((masks >> i) & 1) << int(p)
    return out


def main(M16=600, M64=60):
    rng = np.random.default_rng(20261115)
    res = full_tables(32)
    t0 = time.time()
    acc = Counter()
    for _ in range(M16):
        for k, c in type_histogram(sample(16, rng), CUBE16).items():
            acc[k] += c
    rows16 = [{"type": str(list(t)), "monte_carlo_mean": acc[t] / M16, "exact": float(x)}
              for t, x in sorted(res[16].items(), key=lambda kv: -kv[1])]
    t16 = time.time() - t0
    hf, cr = [], []
    full = (1 << 32) - 1
    for _ in range(M64):
        sups = []
        for side in range(2):
            A0 = sample(16, rng); B0 = sample(16, rng)
            s = half_flat_supports32(A0, B0[rng.permutation(16)])
            sups.append(s); hf.append(len(s))
        cA = Counter(sups[0].tolist())
        perm = rng.permutation(32)
        # crystal of [[A, P B], [A, -P B]] at order 64  <=>  half-flat a, b with complementary supports after P
        cB = Counter((full ^ permute_bits(sups[1], perm)).tolist())
        cr.append(sum(v * cB.get(k, 0) for k, v in cA.items()))
    hf, cr = np.array(hf), np.array(cr)
    x32 = res[32][half_flat_type(32)]
    out = {"seed": 20261115,
           "order16": {"samples": M16, "seconds": round(t16, 1), "rows": rows16},
           "order32_half_flat": {"samples": int(len(hf)), "mean": float(hf.mean()),
                                 "standard_error": float(hf.std(ddof=1) / np.sqrt(len(hf))), "exact": float(x32)},
           "order64_crystals": {"samples": int(len(cr)), "mean": float(cr.mean()),
                                "standard_error": float(cr.std(ddof=1) / np.sqrt(len(cr))),
                                "fraction_with_none": float(np.mean(cr == 0)), "max": int(cr.max()),
                                "exact": float(x32 ** 2 / comb(32, 16))}}
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "monte_carlo.json"), "w") as f:
        json.dump(out, f, indent=1)
    for r in rows16:
        print(f"  {r['type']:46s} {r['monte_carlo_mean']:10.1f} / {r['exact']:10.1f}")
    print(json.dumps({k: v for k, v in out.items() if k != "order16"}, indent=1))


if __name__ == "__main__":
    a = [int(v) for v in sys.argv[1:]]
    main(*a)
