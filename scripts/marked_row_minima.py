"""Certified minima at the two game rates, with or without scalar noise."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import flint
from flint import arb
import numpy as np

from deletion_game_exact import shells, weights
from marked_row_graph import load, scores

MARKED = "4daf9a05a38f4ea7b2aba3b8563c65681cfd9df48affda608b3820a27aafd1b3"
RATES = (64, 16)
SCALE = 10**36


def read(path):
    assert sha256(path.read_bytes()).hexdigest() == MARKED
    with np.load(path) as f:
        return dict(f)


def parameters(den):
    b = arb(den)/(den-2)
    return b, b*b-1


def scalar(delta, z):
    """Cost of the scalar for half-gap delta, probability of plus orientation."""
    if z.is_zero():
        return arb(0), arb(int(delta > 0)) if not delta.is_zero() else arb(1)/2
    f = (delta/(2*z).sqrt()).erf()
    cost = (2*z/arb.pi()).sqrt()*(-delta*delta/(2*z)).exp() + delta*f-abs(delta)
    return cost, (1+f)/2


def fixed(a):
    # Each rounding interval has radius one in units 10^-36.
    y = a*SCALE
    z = int((y.mid()+arb(1)/2).floor().fmpz())
    assert abs(y-z) < 1
    return z


def bounds(a):
    y = a*10**12
    z = int((y.mid()+arb(1)/2).floor().fmpz())
    assert abs(y-z) < 1
    return z


def minima(record, den, signed, gap_coeff, gap_labels):
    n = record["reps"].shape[1]
    d = comb(n, 2)
    b, v = parameters(den)
    z = v*d if signed else arb(0)
    scale = fixed(b)
    offsets = np.array([fixed(scalar(b*int(k)/2, z)[0])
                        for k in gap_labels], dtype=object)
    w = weights(d, 1, den)
    denom = den**d
    # Average each gap count by integer arithmetic, then use rounded values.
    cols = record["coeff"]
    scores_num = sum(w[k]*cols[k].astype(object) for k in range(d+1))
    total = scores_num*scale
    if signed:
        for g, val in enumerate(offsets):
            if not val:
                continue
            counts = sum(w[k]*gap_coeff[g][k].astype(object) for k in range(d+1))
            total += counts*val

    # Certify all strict comparisons against the smallest computed value.
    # Error of a single expectation is strictly below (d+1)/SCALE.
    best = min(total)
    indices = np.flatnonzero(total == best).tolist()
    gap = min(h-best for h in total if h != best)
    assert gap > 2*(d+1)*denom
    # For tied rounded minima require identical distributions of full
    # score first moments and absolute gaps at every flip count.
    i = indices[0]
    for j in indices[1:]:
        assert np.array_equal(cols[:, i], cols[:, j])
        if signed:
            for a in gap_coeff:
                assert np.array_equal(a[:, i], a[:, j])
    score = arb(int(best))/denom/SCALE + arb(0, d+1)/SCALE
    return {"n": n, "den": den, "modified": signed, "indices": indices,
            "minimum": bounds(score), "outside_gap_lower_units":
            int((gap-2*(d+1)*denom)*10**12//(denom*SCALE))}


def compute(data):
    result = []
    for n in (9, 10):
        record = load(n)
        adj = data[f"a{n}"]
        value = scores(record["reps"]).max(axis=1).astype(np.int64)
        assert np.array_equal(value.max(axis=1), record["coeff"][0])
        gaps = abs(value[:, 0]-value[:, 1])
        labels = np.unique(gaps)
        gap_coeff = [np.stack(list(shells((gaps == k).astype(np.int64), adj)))
                     for k in labels]
        d = comb(n, 2)
        assert np.all(sum(gap_coeff) == np.array([comb(d, k)
                                                 for k in range(d+1)])[:, None])
        for den in RATES:
            for signed in (False, True):
                row = minima(record, den, signed, gap_coeff, labels)
                result.append(row)
                print(row, flush=True)
    return result


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("marked", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    flint.ctx.prec = 256
    print("numpy", np.__version__, "flint", flint.__version__, flush=True)
    result = compute(read(args.marked))
    with args.out.open("x") as f:
        json.dump({"minima": result, "scale": 10**12, "radius": 1},
                  f, indent=2, sort_keys=True)
        f.write("\n")
