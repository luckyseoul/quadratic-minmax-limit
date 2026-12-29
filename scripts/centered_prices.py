"""Integer checks for NOTE_2026-12-29_CENTERED_PRICES.md.

Run python3 -B -m scripts.centered_prices from the repository root.
No optimizer or numerical library is used.
"""

from bisect import bisect_left, bisect_right
from decimal import Decimal
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from .centered_fields import GRID, I, INV, S, ceil_div, check, moments, normal_table, ratio

T = 10**12
N = 56
D = 4096
M = 32768
H = 10**165
E = 10**9  # coordinatewise radius in units of 1/S
TABLE = Path("evidence/centered_prices_20261229/table.txt")


def table():
    def integer(s):
        v = Decimal(s) * T
        check(v == int(v) and abs(v) <= T, "value")
        return int(v)

    rows = TABLE.read_text().splitlines()
    m = [[integer(z) for z in line.split()] for line in rows[1:]]
    check(len(m) == N and all(len(row) == N for row in m), "shape")
    check(all(row == [-z for z in rev[::-1]] for row, rev in zip(m, m[::-1])), "oddness")
    return m


def mid(a):
    return (a.lo + a.hi) // 2


def partition():
    normal = normal_table()
    cdf = [mid(x[0]) * N for x in normal]
    positive = []
    for i in range(N//2 + 1, N):
        k = bisect_left(cdf, i * S)
        if cdf[k] - i * S > i * S - cdf[k-1]:
            k -= 1
        positive.append((31*k + 10)//20)
    return [-x for x in reversed(positive)] + [0] + positive


def masses(edges):
    normal = normal_table()
    cdf = [normal[abs(x)][0] if x >= 0 else 1 - normal[-x][0] for x in edges]
    ends = [ratio(0)] + cdf + [ratio(1)]
    return centers([b-a for a, b in zip(ends, ends[1:])])


def centers(row):
    out = [mid(x) for x in row]
    check(all(x.hi - E <= y <= x.lo + E for x, y in zip(row, out)), "coefficient error")
    check(sum(map(abs, out)) <= S + N*E, "coefficient norm")
    return out


def hermite(edges):
    # g_d = He_d / sqrt(d!), brackets at the edges in units of 1/H.
    # For d >= 1 the bin integral of g_d is the difference of
    # -phi*g_(d-1)/sqrt(d) between right and left endpoints.
    norm = normal_table()
    den = [norm[abs(x)][1] for x in edges]
    old = [(0, 0)] * len(edges)
    now = [(H, H)] * len(edges)
    last = 0
    for d in range(1, D + 1):
        root = isqrt(d * H * H)
        after, ends = [], [ratio(0)]
        for x, (l, u), (p, q), density in zip(edges, now, old, den):
            lo = l * S // (root + (l > 0))
            hi = ceil_div(u * S, root + (u < 0))
            ends.append(I(lo, hi) * density)
            # All terms below use units of 1/(GRID*H^2) before division.
            a = min(x*l, x*u) * H - GRID * (last*q + max(q, 0))
            b = max(x*l, x*u) * H - GRID * (last*p + min(p, 0))
            lower = a // (GRID * (root + (a > 0)))
            upper = ceil_div(b, GRID * (root + (b < 0)))
            check(lower <= upper, "recurrence")
            after.append((lower, upper))
        ends.append(ratio(0))
        yield centers([a-b for a, b in zip(ends, ends[1:])])
        last, old, now = root, now, after


def covariance(m, p):
    """Matrices for the first and second intervals in units 1/(S^2 T^2)."""
    rows = list(zip(*m))
    b = [[S * sum(w * (T*T - z*v - T*abs(z-v)) for w, z, v in zip(p, r, s))
          for s in rows] for r in rows]
    mean = [sum(u*y for u, y in zip(p, row)) for row in m]
    a = []
    for i, row in enumerate(m):
        line = []
        for j, other in enumerate(m):
            val = sum(u*v*abs(x-y) for u, x in zip(p, row) for v, y in zip(p, other))
            line.append((T*sum(p))**2 - T*val - mean[i]*mean[j])
        a.append(line)
    return a, b


def quad(h, a):
    return sum(u * sum(v*z for v, z in zip(h, row)) for u, row in zip(h, a))


def coefficients(m, edges):
    p = masses(edges)
    check(abs(sum(p) - S) <= N*E and min(p) > 0, "masses")
    a, b = covariance(m, p)
    # Every expectation in a degree involves at most four signed
    # weights of l1 norm <= 1 + N*E/S and an integrand bounded by 1.
    check((S + N*E)**3 * 4 < 5*S**3, "telescoping bound")

    def projected(h, c):
        lo = quad(h, c) // (S**3 * T**2) - 5*N*E
        return max(0, lo)

    ka, kb = [projected(p, a)], [projected(p, b)]
    for d, h in enumerate(hermite(edges), 1):
        if d == 1:
            def correlation(u, v):
                val = sum(x * sum(y*z for y, z in zip(v, row)) for x, row in zip(u, m))
                return val // (S*T) - 5*N*E
            q1, q2 = correlation(h, p), correlation(p, h)
        ka.append(projected(h, a))
        kb.append(projected(h, b))
    check(min(q1, q2, ka[0]) > 0 and sum(ka) <= kb[0], "join")
    return q1, q2, ka, kb


def budget(poly, j):
    degree = min(D, 1 + 40*M//(M-j))
    val = 0
    for i in range(degree, -1, -1):
        val = poly[i] + (j * val)//M
    return val


def lower_hull(q1, q2, ka, kb):
    # B units 1/(M*S^2), projected energy units 1/S.
    stack = [(0, 0)]
    offset = 0
    for q, poly in ((q1, ka), (q2, kb)):
        for j in range(M):
            x, y = offset + (j+1)*q*q, budget(poly, j)
            check(y >= stack[-1][1], "monotone")
            while len(stack) >= 2:
                (a, b), (c, d) = stack[-2:]
                if (d-b)*(x-c) < (y-d)*(c-a):
                    break
                stack.pop()
            stack.append((x, y))
        offset += M*q*q
    score = sum(isqrt((x-a)*(y-b)//(M*S)) for (a, b), (x, y) in zip(stack, stack[1:]))
    return score, len(stack)-1


def decimal(x):
    return I(x, x).endpoints()[0]


def lower():
    edges = partition()
    q1, q2, ka, kb = coefficients(table(), edges)
    val, count = lower_hull(q1, q2, ka, kb)
    return dict(table_sha256=sha256(TABLE.read_bytes()).hexdigest(), bins=N, edges=edges,
                max_degree=D, rounds=2*M, q1_lower=decimal(q1), q2_lower=decimal(q2),
                first_sum=decimal(sum(ka)), second_constant=decimal(kb[0]),
                second_sum=decimal(sum(kb)), segments=count,
                h_lower=decimal((q1*q1 + q2*q2)//(2*S)), g_lower=decimal(val))

R = ratio(79, 100)
LAM = ratio(29, 100)
BET = ratio(30, 100)
WIDTH = 5
CUT = 6 * GRID


def cells():
    norm = normal_table()
    for i in range(0, CUT, WIDTH):
        mass, first, _ = moments(i, i+WIDTH)
        check(mass.lo > 0, "positive cell")
        rank = norm[i][0] + norm[i+WIDTH][0] - 1
        yield mass, first/mass, rank


def best_h(x, weights, beta, lam):
    # This is a choice of price, not a claim of stationarity.
    # The bins in weights have been thinned for speed.
    h = min(S, x*S//(2*(beta+lam)))
    for _ in range(12):
        dx = x - (2*lam*h)//S
        new = sum(w * min(2*beta, max(-2*beta, dx+y)) for w, y in weights)//(2*beta)
        h = max(-S, min(S, (new+h)//2))
    return h


def chi_upper(t):
    # t bounds the absolute conditional mean of v in units of 1/S.
    if t <= 2*BET.lo:
        return ceil_div(t*t, 4*BET.lo)
    return t - BET.lo


def upper():
    check(CUT % WIDTH == 0 and 2*LAM.hi*INV.hi <= (1-R).sqrt().lo * S,
          "suffix Lipschitz bound")
    xy = list(cells())
    ycells = [(w, (1-R).sqrt()*y - 2*LAM*rank) for w, y, rank in xy]
    # Prices h are odd. Reflect the whole pair to keep X positive.
    suffix = [(w, s*z) for w, z in ycells for s in (-1, 1)]
    coarse = [(mid(w)*8, mid(z)*s) for w, z in ycells[4::8] for s in (-1, 1)]
    ch, penalty = 0, 0
    for p, x, _ in xy:
        xterm = R.sqrt()*x
        h = best_h(mid(xterm), coarse, mid(BET), mid(LAM))
        penalty += 2*p.hi*h*h
        a = xterm - 2*LAM*I(h, h)
        ch += 2*p.hi*sum(w.hi*chi_upper(max(a.hi+y.hi, -a.lo-y.lo)) for w, y in suffix)
    cdf, density, _ = normal_table()[CUT]
    tail = 4 * (density + (1 + 4*LAM)*(1 - cdf))
    remainder = ratio(WIDTH**2, 16*GRID**2) / BET
    price = I(0, ceil_div(penalty, S*S))
    mean = I(0, ceil_div(ch, S*S))
    bound = LAM + BET + LAM*price + mean + tail + remainder
    a = R*LAM + BET
    top = 2*bound*(bound/(3*a)).sqrt()/3
    return dict(r=decimal(R.lo), lam=decimal(LAM.lo), beta=decimal(BET.lo),
                width=decimal(ratio(WIDTH, GRID).lo),
                squared_price_upper=decimal(price.hi), chi_at_means_upper=decimal(mean.hi),
                tail_upper=decimal(tail.hi), remainder_upper=decimal(remainder.hi),
                d_upper=decimal(bound.hi), g_upper=decimal(top.hi))


if __name__ == "__main__":
    print(json.dumps({"lower": lower(), "upper": upper()}, indent=2))
