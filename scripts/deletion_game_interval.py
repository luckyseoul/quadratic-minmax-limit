"""Verify a four-edge barrier on an entire interval of flip probabilities.

The shell polynomials and representatives are the only inputs. No use
of pynauty, saved distances, quotient adjacency, or floating point.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np


def signature(a):
    """Multisets of incident signed triangle counts, invariant under switching."""
    n = len(a)
    # Triangle ijk has negative sign if (ik) and (jk) disagree after
    # switching the j-th row so that (ij) becomes positive.
    rows = []
    for i in range(n):
        row = []
        for j in range(n):
            if i == j:
                continue
            k = (a[i] ^ a[j]).bit_count()
            row.append(n-k if a[i] >> j & 1 else k)
        rows.append(tuple(sorted(row)))
    return tuple(sorted(rows))


def delete(a, i):
    vertices = [j for j in range(len(a)) if j != i]
    return tuple(sum(((a[j] >> u) & 1) << h for h, u in enumerate(vertices))
                 for j in vertices)


def trials(a, k):
    """All labeled ways to reverse k distinct edges."""
    for edits in combinations(tuple(combinations(range(len(a)), 2)), k):
        b = list(a)
        for i, j in edits:
            b[i] ^= 1 << j
            b[j] ^= 1 << i
        yield edits, tuple(b)


def transform(d, lo, hi, den):
    """For q = (lo+hi*z)/(den*(1+z)), columns are powers of z."""
    assert 0 < lo < hi < den
    return np.array([[sum(comb(k, j)*lo**(k-j)*hi**j *
                          comb(d-k, h-j)*(den-lo)**(d-k-h+j)*(den-hi)**(h-j)
                          for j in range(max(0, h-d+k), min(h, k)+1))
                      for h in range(d+1)] for k in range(d+1)], dtype=object)


def prove(folder, lo, hi, den):
    with np.load(folder/"polynomials_10.npz") as p:
        full, coeff = p["reps"], p["coeff"]
    with np.load(folder/"polynomials_9.npz") as p:
        sub, rows = p["reps"], p["coeff"]
    assert full.shape == (33120, 10) and sub.shape == (2038, 9)
    assert coeff.shape == (46, len(full)) and rows.shape == (37, len(sub))
    assert lo*16 < den < hi*16
    at = 25983
    # Coefficients of 45-edge common-denominator polynomial.
    matrix = transform(45, lo, hi, den)
    high = coeff[:, at].astype(object) @ matrix
    other = np.delete(coeff.T, at, axis=0)
    assert ((other.astype(object) @ matrix) > high).all()
    padded = np.array([np.convolve(v.astype(object), [comb(9, j) for j in range(10)])
                       for v in rows.T]) @ matrix
    good = np.flatnonzero((20*padded < 17*high).all(axis=1)).tolist()
    assert good == [1975]
    assert (20*np.delete(padded, good, axis=0) > 17*high).all()

    lookup = {}
    for j, rep in enumerate(sub):
        key = signature(tuple(map(int, rep)))
        lookup.setdefault(key, []).append(j)
    # For ambiguous fingerprints, only an assertion shared by all
    # compatible representatives may be used.
    target = signature(tuple(map(int, sub[good[0]])))
    assert lookup[target] == good
    winner = tuple(map(int, full[at]))
    roots, neighbors = Counter(), Counter()
    tested = [0]*5
    hits = []
    for i in range(10):
        a = delete(winner, i)
        start = lookup[signature(a)]
        assert len(start) == 1
        roots[start[0]] += 1
        for k in range(5):
            for edits, b in trials(a, k):
                tested[k] += 1
                sig = signature(b)
                if k == 1:
                    for j in lookup[sig]:
                        assert (padded[j] > padded[start[0]]).all()
                    neighbors[tuple(lookup[sig])] += 1
                if sig == target:
                    assert k == 4
                    hits.append((i, edits))
    assert tested == [10*comb(36, k) for k in range(5)] and hits
    return dict(interval=[str(Fraction(lo, den)), str(Fraction(hi, den))],
                degree=45, full=at, reaches=good, deletion_counts=roots,
                first_move_fingerprints=len(neighbors), first_strictly_worse=tested[1],
                tested=tested, repairs_by_vertex=Counter(i for i, _ in hits),
                first_repair=hits[0], total_repairs=len(hits))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--interval", nargs=3, type=int, default=(31, 33, 512))
    args = parser.parse_args()
    print(json.dumps(prove(args.folder, *args.interval), indent=2, sort_keys=True))
