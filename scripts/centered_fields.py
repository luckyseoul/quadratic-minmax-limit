"""Rational enclosures for the two-coordinate Gaussian test.

All interval endpoints are integers in units of 1/S.  No floating point,
external input or third-party code.  See NOTE_2026-12-14_TERMINAL_REGION.md
for the inequalities, derivative bounds and provenance.
"""

from dataclasses import dataclass
from functools import cache
from math import isqrt
import json


S = 10**22
GRID = 1000
N = 4096
PANELS = 512


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def ceil_div(a, b):
    return -(-a // b)


def ratio(a, b=1):
    return I(a * S // b, ceil_div(a * S, b))


def interval(x):
    return x if isinstance(x, I) else ratio(x)


@dataclass(frozen=True, slots=True)
class I:
    lo: int
    hi: int

    def __post_init__(self):
        check(type(self.lo) is type(self.hi) is int and self.lo <= self.hi, "bad interval")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, x):
        x = interval(x)
        return I(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if type(x) is int:
            return I(x * self.lo, x * self.hi) if x >= 0 else (-self) * (-x)
        p = (self.lo * x.lo, self.lo * x.hi, self.hi * x.lo, self.hi * x.hi)
        return I(min(p) // S, ceil_div(max(p), S))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = interval(x)
        check(x.lo > 0, "positive denominator required")
        d = x.hi if self.lo >= 0 else x.lo
        e = x.lo if self.hi >= 0 else x.hi
        return I(self.lo * S // d, ceil_div(self.hi * S, e))

    def __rtruediv__(self, x):
        return interval(x) / self

    def sqrt(self):
        check(self.lo >= 0, "negative radicand")
        return I(isqrt(self.lo * S), isqrt(self.hi * S) + 1)

    def widen(self, radius):
        return I(self.lo - radius, self.hi + radius)

    def endpoints(self):
        def decimal(x):
            whole, units = divmod(abs(x), S)
            return ("-" if x < 0 else "") + f"{whole}.{units:022d}"
        return [decimal(self.lo), decimal(self.hi)]


def atan_inv(d):
    # Alternating series through 20 terms and the next term.
    a = sum(ratio((-1)**k, (2*k + 1) * d**(2*k + 1)) for k in range(20))
    return I(a.lo, (a + ratio(1, 41 * d**41)).hi)


PI = 16 * atan_inv(5) - 4 * atan_inv(239)
INV = 1 / (2 * PI).sqrt()


def exp_floor(x):
    """Within two units of S*exp(-x/S), x >= 0. See the note."""
    check(x >= 0, "negative argument")
    if x > 64 * S:
        return 0
    scale = 10**55
    m = 90
    u = scale - x * scale // (S << m)
    for _ in range(m):
        u = u * u // scale
    return u * S // scale


def decay(x):
    return I(max(0, exp_floor(x.hi) - 2), min(S, exp_floor(x.lo) + 2))


def phi(x):
    return INV * decay(x * x / 2)


@cache
def normal_table():
    # Integrate from 0 on the positive half-line. At mesh point x
    # store Phi(x), phi(x) and an upper bound for E[(N-x)_+].
    origin = ratio(1, 2)
    table = [(origin, INV, INV.hi)]
    cumulative = origin
    err = ceil_div(90 * S, 2880 * GRID**4)
    for i in range(1, 9 * GRID + 1):
        x = ratio(i, GRID)
        mid = phi(ratio(2*i - 1, 2 * GRID))
        density = phi(x)
        cumulative += (table[-1][1] + 4 * mid + density) / (6 * GRID)
        cdf = cumulative.widen(err)
        tail = density - x * (1 - cdf)
        table.append((cdf, density, min(density.hi, tail.hi)))
    return table


def pos_upper(d, v, table):
    """Upper numerator for E[(d/S+(v/S)N)_+]. Input and output in units of 1/S."""
    check(v >= 0, "negative deviation")
    if not v:
        return max(0, d)
    i, rem = divmod(abs(d) * GRID, v)
    if i >= len(table)-1:
        extra = v * table[-1][1].hi
    else:
        extra = (v-rem)*table[i][2] + rem*table[i+1][2]
    return max(0, d) + ceil_div(extra, S)


def moments(l, r):
    """Integrals of 1,x,x^2 against phi from l/GRID to r/GRID."""
    def at(k):
        cdf, density, _ = normal_table()[abs(k)]
        return (cdf if k >= 0 else 1-cdf), density
    p, f = at(l)
    q, g = at(r)
    return q-p, f-g, q-p + (l*f - r*g)/GRID


U = (0, 727, 1012, 1168, 1238)
V = (0, 543, 765, 905, 1000)
KNOT = tuple(ratio(u, GRID) for u in U)
SLOPE = tuple(ratio(V[i]-V[i-1], U[i]-U[i-1]) for i in range(1, 5))
DROP = tuple(a-b for a, b in zip(SLOPE, SLOPE[1:] + (0,)))
A = ratio(403, 1000)
C = 1 - A*A


def line(i):
    # i = 0,...,3 indexes the positive pieces, the first extends to -727.
    h = SLOPE[i]
    return h, ratio(V[i], GRID) - KNOT[i]*h


def initial():
    q = k1 = g0 = ratio(0)
    for i in range(4):
        h, b = line(i)
        p, f, s = moments(U[i], U[i+1])
        q += 2*h*p
        g0 += 2*h*h*p
        k1 += 2*((1-b*b)*p - 2*b*h*f - h*h*s)
    return q, k1, g0


@cache
def corners():
    out = []
    for i, x in enumerate(KNOT[1:]):
        for j, y in enumerate(KNOT[1:i+2]):
            coef = (1 if i == j else 2) * DROP[i]*DROP[j]
            out.append((coef, (x+y)*(x+y)/4, (x-y)*(x-y)/4))
    return out


def derivatives(t):
    if t.hi == 0:
        return ratio(0), ratio(0)
    z = A*t*t
    zz = z*z
    y = 2-zz
    den = PI*y.sqrt()
    hsum = sum(g*x*decay(x*x/y) for g, x in zip(DROP, KNOT[1:]))
    gsum = sum(k*(decay(a/y + b/zz) - decay(b/y + a/zz)) for k, a, b in corners())
    return 4*A*z*t*hsum/(den*y), -4*A*t*gsum/den

def profile():
    """Enclose all nodes for the Stieltjes integral, including its two endpoints."""
    check(N % (2*PANELS) == 0, "outer panels must end at nodes")
    q, k1, g0 = initial()
    check(g0.hi < S, "Cauchy bound for G")
    h, g = q/PI.sqrt(), g0
    nodes = []
    tail = []
    i_err = ceil_div(S * 60_000_000, 2880 * N**4)
    for i in range(N+1):
        t = ratio(i, N)
        dh, dg = derivatives(t)
        if i:
            mh, mg = derivatives(ratio(2*i-1, 2*N))
            h += (ph + 4*mh + dh)/(6*N)
            g += (pg + 4*mg + dg)/(6*N)
        ph, pg = dh, dg
        z = A*t*t
        v = h.widen(i_err) - z*g.widen(i_err)
        check(v.lo > S//10 + ceil_div(8*S, N) and v.hi < 4*S - ceil_div(8*S, N),
              "global V bounds")
        tail.append((t*v, t*t*v.sqrt()))
        if i % (N//PANELS) == 0:
            nodes.append((1-z*z, (z/v).sqrt()))

    def integrate(j, at, order4):
        if not at:
            return ratio(0)
        # Sum full Simpson panels once, only then add the analytic error.
        val = sum(tail[i][j] * (1 if i == 0 or i == at else 4 if i % 2 else 2)
                  for i in range(at+1))
        return (val / (3*N)).widen(ceil_div(order4*S, 180*N**4))

    kc = k1 - 4*A*integrate(0, N, 300_000)
    factor = 4*A*A.sqrt()
    sums = [factor*integrate(1, i*(N//PANELS), 40_000_000) for i in range(PANELS+1)]
    b = (C*kc).sqrt()+sums[-1]
    sigma = (k1-b*b).sqrt()
    root_s = (kc/C).sqrt()
    check((1/nodes[-1][1]).hi < root_s.lo and root_s.hi < b.lo, "bridge signs")
    check(sigma.lo > 0, "two-dimensional test")
    return q, k1, kc, b, sigma, [
        (r, w, (f-b*(1-r))/sigma) for (r, w), f in zip(nodes, sums)
    ]


def hat_weights(knots, use_profile):
    """Integrals of linear hat functions against phi times 1-p or just phi."""
    weights = [ratio(0)] * len(knots)
    for j, (l, r) in enumerate(zip(knots, knots[1:])):
        m0, m1, m2 = moments(l, r)
        if use_profile:
            h, b = piece(l, r)
            m0, m1 = (1-b)*m0 - h*m1, (1-b)*m1 - h*m2
        weights[j] += (r*m0 - GRID*m1)/(r-l)
        weights[j+1] += (GRID*m1 - l*m0)/(r-l)
    check(all(w.lo > 0 for w in weights), "positive hat weights")
    return weights


def piece(l, r):
    check(-U[1] <= l <= r <= U[-1], "outside decision interval")
    i = next(i for i in range(4) if r <= U[i+1])
    check(i == 0 or l >= U[i], "straddles a profile knot")
    return line(i)


def p_value(x):
    h, b = piece(x, x)
    return b + h*ratio(x, GRID)


def region():
    # Include all profile knots to integrate 1+p exactly by interpolation.
    xs = sorted({-600, *range(-550, 1201, 50), *U[1:]})
    ys = list(range(3000, 4501, 250))
    wx = hat_weights(xs, True)
    wy = hat_weights(ys, False)
    return [(ratio(x, GRID), ratio(y, GRID), 2*mx*my, 1+p_value(x))
            for x, mx in zip(xs, wx) for y, my in zip(ys, wy)]


def majorant():
    first = SLOPE[0]
    terms = [(first.hi, (-1/first).lo)]
    for x, a, b in zip(KNOT[1:], SLOPE, SLOPE[1:]):
        check(a.hi < b.lo, "convex profile on positive pieces")
        terms.append(((b-a).hi, x.lo))
    return terms


def cost(nodes, points):
    """Upper endpoint for B. Accumulate the integer products without rounding."""
    table, terms = normal_table(), majorant()
    total = 0
    for (r1, w1, z1), (r2, w2, z2) in zip(nodes, nodes[1:]):
        check(r1.lo > r2.hi > 0 and w2.lo > w1.hi, "ordered nodes")
        z = max(0, min(z1.lo, z2.lo))
        v = isqrt(S*S - r2.lo**2 - z*z) + 1
        top = 0
        for x, y, mass, _ in points:
            check(y.lo >= 0, "nonnegative W on the chosen half")
            m = ceil_div(max(r1.hi*x.hi, r2.lo*x.hi) - z*y.lo, S)
            top += mass.hi * sum(h * pos_upper(m-u, v, table) for h, u in terms)
        total += (w2.hi - w1.lo) * top
    return ceil_div(total, S**3)


def certify():
    q, k1, kc, b, sigma, nodes = profile()
    points = region()
    x = sum(m*x for x, _, m, _ in points)
    y = sum(m*y for _, y, m, _ in points)
    e0 = sum(m*e for _, _, m, e in points)
    upper = cost(nodes, points)
    coefficient = q + x - b*y/sigma
    check(coefficient.lo > 0 and y.lo > 0, "signs in the cost formula")
    base = q*b
    g = base + b*x + sigma*y - coefficient*I(upper, upper) - y*e0/sigma
    h = ((q+x)*(q+x) + y*y)/2
    check(g.lo > ratio(4552, 10000).hi, "score threshold")
    check(h.lo > ratio(19, 100).hi, "triangle threshold")
    return {
        "units": "decimal endpoints rounded outwards",
        "N": N, "panels": PANELS, "normal_step": f"1/{GRID}",
        "intervals": {k: v.endpoints() for k, v in [
            ("q", q), ("K1", k1), ("Kc", kc), ("b", b), ("sigma", sigma),
            ("Kprime_c", 1/(nodes[-1][1]*nodes[-1][1])), ("s", kc/C),
            ("base", base), ("X", x), ("Y", y), ("E0", e0),
            ("coefficient", coefficient), ("h", h)]},
        "B_upper": I(upper, upper).endpoints()[1],
        "g_lower": g.endpoints()[0],
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
