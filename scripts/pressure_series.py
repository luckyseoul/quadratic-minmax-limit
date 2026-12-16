"""Exact Taylor polynomials of the two-temperature pressure, via stored orbits.

Each coefficient is an exponential generating coefficient in the raw
spin coupling t. Polynomials in y and z are ordinary. The proof of the
size bound, normalization and reconstruction appears in the accompanying
note. No real-temperature or asymptotic value is inferred numerically.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial
import os
from pathlib import Path
import socket

import numpy as np


D = 20
STORED = Path("evidence/deletion_game_20261215/exact")
BINOM = [[comb(i, j) for j in range(i+1)] for i in range(D+1)]


def univariate_log(mom):
    """Log of a unit series in the basis t^j/j!."""
    assert mom[0] == 1
    out = [0]
    for i in range(1, len(mom)):
        out.append(mom[i]-sum(BINOM[i-1][j-1]*out[j]*mom[i-j]
                              for j in range(1, i)))
    return out


SIGN = univariate_log([int(i % 2 == 0) for i in range(D+1)])


def spin_cumulants(energies):
    # One representative of each global spin pair. Walsh moments are integers.
    sums = [0]*(D+1)
    for e, m in Counter(energies).items():
        val = m
        for k in range(D+1):
            sums[k] += val
            val *= e
    assert all(x % len(energies) == 0 for x in sums)
    return univariate_log([x//len(energies) for x in sums])


def add_power(last, base, degree=D):
    """Compute f^r/r! from the previous divided power and f by differentiating.

    Keys are (raw Taylor degree, y degree). All coefficients are integral.
    """
    out = defaultdict(int)
    for (i, p), x in last.items():
        for (j, q), y in base.items():
            if i+j <= degree:
                out[i+j, p+q] += BINOM[i+j-1][i]*x*y
    return {k: v for k, v in out.items() if v}


def integrand(kappa):
    """Return coefficients of exp(z*(F - edges*t^2/2)), excluding the unit."""
    assert kappa[1] == 0
    f = {(j, 0): kappa[j] for j in range(4, D+1, 2) if kappa[j]}
    b = {(j, 0): kappa[j] for j in range(3, D-2, 2) if kappa[j]}
    part = {(0, 0): 1}
    for r in range(1, D//3+1):
        part = add_power(part, b)
        if r % 2 == 0:
            for (j, p), val in part.items():
                assert p == 0
                f[j, r-1] = SIGN[r]*val
    part = {(0, 0): 1}
    for k in range(1, D//4+1):
        part = add_power(part, f)
        for (j, p), val in part.items():
            yield (j, p, k), val


def power_log(series):
    """Multivariate log, differentiating in the Taylor variable."""
    out = {}
    for r in range(4, D+1, 2):
        row = defaultdict(int, {key: v for key, v in series.items() if key[0] == r})
        for (i, p, k), x in out.items():
            for (j, q, l), y in series.items():
                if i+j == r:
                    row[r, p+q, k+l] -= BINOM[r-1][i-1]*x*y
        out.update({key: v for key, v in row.items() if v})
    return out


def chunk(args):
    reps, sizes, maxima = args
    n = reps.shape[1]
    x = np.array([(1,)+t for t in product((-1, 1), repeat=n-1)], dtype=np.int16)
    i, j = np.triu_indices(n, 1)
    a = 1-2*((reps[:, i].astype(np.int16) >> j) & 1)
    scores = a.astype(np.int16) @ (x[:, i]*x[:, j]).T.copy()
    assert np.array_equal(np.abs(scores).max(axis=1), maxima)
    total = defaultdict(int)
    for energies, size in zip(scores.tolist(), sizes.tolist(), strict=True):
        kappa = spin_cumulants(energies)
        assert kappa[2] == comb(n, 2)
        for key, val in integrand(kappa):
            total[key] += val*size
    return dict(total)


def characteristic(n, pool):
    if n < 3:
        # The single edge case has no spin fluctuations beyond log cosh.
        return {(r, 0, 1): SIGN[r] for r in range(4, D+1, 2)} if n == 2 else {}
    if n == 3:
        reps = np.array([[0, 0, 0], [0, 4, 2]], dtype=np.uint16)
        sizes, maxima = np.ones(2, dtype=np.int64), np.array([3, 3])
    else:
        with np.load(STORED/f"polynomials_{n}.npz") as rec:
            reps, sizes, maxima = rec["reps"], rec["sizes"], rec["coeff"][0]
    count = 1 << (comb(n, 2)-n+1)
    assert int(sizes.sum()) == count and sizes.min() > 0
    print("order", n, "classes", len(sizes), "mass", count, flush=True)
    tasks = ((reps[i:i+128], sizes[i:i+128], maxima[i:i+128])
             for i in range(0, len(reps), 128))
    total = defaultdict(int)
    for part in pool.map(chunk, tasks):
        for key, val in part.items():
            total[key] += val
    assert all(x % count == 0 for x in total.values())
    return power_log({key: val//count for key, val in total.items() if val})


def newton(values):
    """Return coefficients in the binomial basis C(n,j)."""
    row = list(values)
    out = []
    while row:
        out.append(row[0])
        row = [b-a for a, b in zip(row, row[1:])]
    while out and not out[-1]:
        out.pop()
    return out


def reconstruct(data):
    # The omitted quadratic piece is exactly (n-1)c^2/(4n).
    terms = []
    limits = defaultdict(Fraction)
    for j, p, k in sorted(set().union(*data)):
        vals = [rec.get((j, p, k), 0) for rec in data]
        poly = newton(vals)
        m = j//2
        v = len(poly)-1
        assert v <= m
        assert v+k <= m+2+p-(2 if p else 0), (j, p, k, v)
        if v+k == m+2+p:
            limits[j, k-1] += Fraction((-1)**(k-1)*poly[v], factorial(j)*factorial(v))
        terms.append(dict(degree=j, phase_power=p, factors=k, newton=poly))
    return {"unit": "raw coupling, exponential Taylor coefficients, omitted quadratic term",
            "max_degree": D, "terms": terms,
            "limits": [[j, e, str(w)] for (j, e), w in sorted(limits.items()) if w]}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    assert 0 < args.workers <= len(os.sched_getaffinity(0))
    print(socket.gethostname(), "workers", args.workers, "numpy", np.__version__, flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        data = [characteristic(n, pool) for n in range(D//2+1)]
    result = reconstruct(data)
    print("terms", len(result["terms"]), "limiting terms", result["limits"])
    with args.out.open("x") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    print("sha256", sha256(args.out.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
