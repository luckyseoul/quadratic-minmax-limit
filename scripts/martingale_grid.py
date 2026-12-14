"""Verify the piecewise linear martingale certificate with integers alone."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1] / "evidence/martingale_grid_20261214"
M = 10**10
N = 384
T = 480
S = 12*M**3*N**2


def require(ok):
    if not ok:
        raise ValueError("invalid grid certificate")


def read_table(name, rows, columns):
    raw = (ROOT / name).read_bytes()
    print(name, sha256(raw).hexdigest())
    table = [list(map(int, row.split())) for row in raw.splitlines()]
    require(len(table) == rows and all(len(row) == columns for row in table))
    for row in table:
        require(all(0 <= x <= M for x in row))
    return table


def masses(t):
    # Per signed knot, without endpoints, in units of 1/(2M).
    z = [2*(M-t[0])] + [u-v for u, v in zip(t, t[1:])]
    require(min(z) >= 0)
    return z


def total(row):
    return 2*sum(row)-row[0]


def interval(args):
    left, right, cuts = args
    z, w = masses(left), masses(right)
    delta = [v-u for u, v in zip(left, right)]
    require(min(delta) >= 0)
    suffix = [0]*N
    acc = 0
    for i in reversed(range(N)):
        acc += delta[i]
        suffix[i] = acc

    # All quantities from here through the two square roots are scaled by S.
    factor = S // (6*M*N*N)
    lower = [(6*a+min(0, v-u))*factor for a, u, v in zip(suffix, z, w)]
    require(min(lower) >= 0)
    variance = (6*total(suffix)-delta[-1])*factor
    require(variance >= total(lower))
    # Cross-check by the second moments of the endpoint atoms and hats.
    require(variance == factor * (
        sum((6*i*i+1)*(w[i]-z[i]) for i in range(1, N))
        + (w[0]-z[0])//2 + 6*N*N*delta[-1]))
    factors = []
    for j, cut in enumerate(cuts):
        p = [((2-j)*u+j*v)*(S//(4*M)) for u, v in zip(z, w)]
        require(total(p) == S-((2-j)*left[-1]+j*right[-1])*(S//(2*M)))
        e = [min(a, y*cut**2//(M*M)) for a, y in zip(lower, p)]
        require(all(y*cut**2 % (M*M) == 0 for y in p))
        U = isqrt((variance-total(e))*S)
        V = total([isqrt(x*y) for x, y in zip(p, e)])
        factors.append((U, V))
    # Product of the two chords on each of two half intervals.
    return sum(u*(2*v+b)+a*(v+2*b)
               for (u, v), (a, b) in zip(factors, factors[1:]))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    t = read_table("tails.txt", T+1, N)
    c = read_table("cuts.txt", T, 3)
    require(t[0] == [0]*N and t[-1] == [M]*N)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        num = sum(pool.map(interval, zip(t, t[1:], c), chunksize=8))
    den = 12*S*S
    print("numerator", num)
    print("denominator", den)
    print("floor times 10^12", num*10**12//den)
    require(num*10**4 > 4153*den)
    print("verified strict lower bound 4153/10000")


if __name__ == "__main__":
    main()
