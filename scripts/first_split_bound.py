"""Integer certificate for the first-split entropy inequality.

All fractions in the subdivision are dyadic. Probability intervals and
entropy bounds use the common denominator SCALE. No floating point choices
or unverified numerical libraries enter acceptance. See the companion note.
"""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import product
from math import factorial, isqrt
import argparse
import json


S = Q(289, 50)
T = Q(227, 10)
TAU = Q(114, 5)
K = 512
ALPHA = TAU**2/K
SUM = Q(14, 5)
EPS = Q(1, 100000)
B0, B1 = Q(1, 8000), Q(1, 1000)
SCALE = 1 << 58
BITS = 15
BASE = 1 << BITS
TOTAL = BASE**3
UNITS = 16
TARGET = Q("0.49978")


def down(q):
    return q.numerator*SCALE//q.denominator


def up(q):
    return -down(-q)


def div_up(n, d):
    return -(-n//d)


def atanh_log(lo, hi):
    """Bounds on 2 atanh(t), lo/SCALE <= t <= hi/SCALE <= 1/3+ulp."""
    assert 0 <= lo <= hi <= div_up(SCALE, 3)
    a, b = lo, hi
    l = u = 0
    for k in range(1, 38, 2):
        l += a//k
        u += div_up(b, k)
        a = a*lo*lo//(SCALE*SCALE)
        b = div_up(b*hi*hi, SCALE*SCALE)
    # The remaining terms, with the outer 2, cost at most 3*t**39/39.
    return 2*l, 2*u+div_up(3*b, 39)


LOG2_L, LOG2_U = atanh_log(SCALE//3, div_up(SCALE, 3))


def neg_log(lo):
    """Enclose -log(lo/SCALE) for positive integer lo."""
    assert 0 < lo <= SCALE
    j = SCALE.bit_length()-lo.bit_length()
    if (lo << j) > SCALE:
        j -= 1
    x = lo << j
    den = SCALE+x
    num = (SCALE-x)*SCALE
    l, h = atanh_log(num//den, div_up(num, den))
    return j*LOG2_L+l, j*LOG2_U+h


@lru_cache(maxsize=524288)
def term(x):
    """Enclose -p log(p) at p=x/SCALE."""
    if not x:
        return 0, 0
    # A chord on a normalized log grid would also work. Use the full series
    # only on the grid and bound the remaining relative correction directly.
    k = max(x.bit_length()-14, 0)
    a = (x >> k) << k
    l, h = grid_log(a)
    # (x-a)/x <= log(x/a) <= (x-a)/a.
    return x*l//SCALE-div_up((x-a)*x, a), div_up(x*h, SCALE)-(x-a)


@cache
def grid_log(a):
    return neg_log(a)


def ent_interval(l, u):
    """For p in [l,u]/SCALE exploit concavity and entropy continuity."""
    assert 0 <= l <= u <= SCALE and u-l <= 16
    # |f(p)-f(l/SCALE)| <= max(f(delta),delta), delta=(u-l)/SCALE.
    # Here f(delta) <= 41*delta for nonzero delta and log(SCALE)<41.
    ll, lu = term(l)
    return min(ll, term(u)[0]), lu+41*(u-l)


def pi_bounds():
    def atan(d):
        low = sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(40))
        return low, low+Q(1, 81*d**81)
    a, b = atan(5)
    c, d = atan(239)
    return 16*a-4*d, 16*b-4*c


@cache
def cdf(z):
    """Normal probability bounds with outward rounding to SCALE."""
    if z < 0:
        a, b = cdf(-z)
        return SCALE-b, SCALE-a
    if not z:
        return SCALE//2, SCALE//2
    lo, hi = pi_bounds()
    unit = 1 << 110
    cl = isqrt(unit**2*hi.denominator//(2*hi.numerator))
    cu = isqrt(unit**2*lo.denominator//(2*lo.numerator))+1
    t = high = z
    for j in range(1, 211):
        t *= -z*z/(2*j)
        high += t/(2*j+1)
    low = high-t*z*z/(2*211*423)
    assert 0 < low <= high
    a = down(Q(1, 2)+low*cl/unit)
    b = min(SCALE, up(Q(1, 2)+high*cu/unit))
    assert a <= b <= a+2
    return a, b


@cache
def channel():
    """Bins from -6 to 6 at spacing 1/5 and both infinite tails."""
    data = []
    for j in (0, 1, -1, 2, -2):
        points = [(0, 0)] + [cdf(Q(i, 5)-Q(17*j, 10)) for i in range(-30, 31)]
        points.append((SCALE, SCALE))
        bins = [(max(0, c-b), d-a) for (a, b), (c, d) in zip(points, points[1:])]
        assert sum(l for l, _ in bins) <= SCALE <= sum(u for _, u in bins)
        data.append(bins)
    # Symmetric mixtures need the positive half only. Double the symbol
    # probabilities before weighting so that every interval endpoint is integral.
    cells = []
    for i in range(31, 62):
        row = []
        for j in (0, 1, 3):
            k = j+(j != 0)
            row.extend(data[j][i][t]+data[k][i][t] for t in (0, 1))
        cells.append(tuple(row))
    ent = [sum(ent_interval(*v)[1] for v in data[j]) for j in (0, 1, 3)]
    return cells, ent


@lru_cache(maxsize=524288)
def information(z, u):
    # The input is zero or plus/minus amplitudes 1/sqrt(2), sqrt(2).
    # After multiplying by sqrt(S), the positive offsets are 1.7 and 3.4.
    d = TOTAL-z-u
    assert min(d, z, u) >= 0
    cells, h = channel()
    entropy = 0
    for a, b, c, f, g, j in cells:
        low = (a*d+c*z+g*u)//(2*TOTAL)
        high = div_up(b*d+f*z+j*u, 2*TOTAL)
        entropy += 2*ent_interval(low, high)[0]
    return max(0, entropy-div_up(h[0]*d+h[1]*z+h[2]*u, TOTAL))


def probabilities(p, y, r):
    """Weights in order (both zero, one nonzero, equal, opposite)."""
    z = 2*min(p, BASE-p)*y
    full = p*BASE-z//2
    return ((BASE*BASE-p*BASE-z//2)*BASE, z*BASE, full*r, full*(BASE-r))


@lru_cache(maxsize=524288)
def vertex(p, y, r):
    d, z, u, v = weights = probabilities(p, y, r)
    assert min(weights) >= 0 and sum(weights) == TOTAL
    a = p*SCALE//BASE
    entropy = term(a)[0]+term(SCALE-a)[0]
    pair = sum(term(x*SCALE//TOTAL)[1] for x in weights)
    pair += div_up((u+v+2*z)*LOG2_U, TOTAL)
    info = information(z, u)+information(z, v)
    cost = div_up(ALPHA.numerator*p*(BASE-p)*SCALE, ALPHA.denominator*BASE**2)
    return weights, entropy+(info-pair)//2-cost+down(B0+B1*Q(p, BASE))


@cache
def cost_weights(left, right):
    c = max(SUM-2, min(Q(1), SUM*Q(left+right, 2*BASE)))
    b = (SUM-c)/2
    return neg_log(down(c))[1], neg_log(down(b))[1]


def jensen(l, u):
    """Upper bound on any interpolation loss for -x log x on [l,u]/TOTAL."""
    if l == u:
        return 0
    ans = div_up(3*(u-l)*SCALE, 8*TOTAL)
    if l:
        ans = min(ans, div_up((u-l)**2*SCALE, 8*l*TOTAL))
    return ans


def certify_domain(task):
    root = task
    stack = [root]
    visited = terminal = deepest = 0
    margin = SCALE
    while stack:
        box = stack.pop()
        visited += 1
        left, right = box[0]
        c, b = cost_weights(left, right)
        values, vectors = [], []
        for p, y, r in product(*box):
            w, val = vertex(p, y, r)
            vectors.append(w)
            values.append(val-div_up(p*c+(BASE-p)*b, BASE))
        loss = div_up(sum(jensen(min(x), max(x)) for x in zip(*vectors)), 2)
        loss += up(ALPHA*Q((right-left)**2, 4*BASE**2))
        gap = min(values)-loss
        if gap >= 0:
            terminal += 1
            margin = min(gap, margin)
            deepest = max(deepest, sum(BITS-((r-l).bit_length()-1) for l, r in box))
            continue
        if min(values) < -SCALE//10000:
            # Allow changing the weights on a smaller interval before rejecting.
            for p, y, r in product(*box):
                cc, bb = cost_weights(p, p)
                v = vertex(p, y, r)[1]-div_up(p*cc+(BASE-p)*bb, BASE)
                if v < 0:
                    raise AssertionError(("point bound failed", p, y, r, v))
        choices = []
        for i, (l, r) in enumerate(box):
            if r-l <= 1:
                continue
            inc = 1 << (2-i)
            cost = sum(max(jensen(min(x[j], x[j+inc]), max(x[j], x[j+inc]))
                           for j in range(8) if not j & inc) for x in zip(*vectors))
            if i == 0:
                cost += up(ALPHA*Q((r-l)**2, 2*BASE**2))
            choices.append((cost, i))
        if not choices:
            raise AssertionError(("subdivision exhausted", box, gap))
        _, axis = max(choices)
        l, r = box[axis]
        mid = (l+r)//2
        for interval in ((l, mid), (mid, r)):
            stack.append(box[:axis]+(interval,)+box[axis+1:])
    return root, visited, terminal, deepest, margin


def gaussian_bound():
    def mul(a, b):
        z = [Q(0)] * (len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                z[i+j] += x*y
        return z

    t, y0 = T, Q(27, 20)
    assert 2/sum((t*Q(7, 8)**2/y0)**i/factorial(i) for i in range(60)) < EPS
    assert sum(1/sum((t*x*x/y0)**i/factorial(i) for i in range(60))
               for x in (Q(1, 8), Q(1, 2), Q(1))) < 1
    y = [y0, Q(1)]
    y2 = mul(y, y)

    def factor(q):
        return [y0*y0+q*y0+q*q/2, 2*y0+q, Q(1)]

    short, long = factor(t/4), factor(t)
    den = mul(short, long)
    num = [v+x+(SUM-2)*w for v, x, w in zip(den, mul(y2, long), mul(y2, short))]
    a = S/(2*t)
    lhs, rhs = mul(y, mul(den, den)), mul([1-a+a*y0, a], mul(num, num))
    assert len(lhs) == len(rhs) == 10
    assert all(x > y for x, y in zip(lhs, rhs))
    assert S/2 == Q(17, 10)**2
    assert TAU > T and 0 < B1 < 1
    rate = EPS+B0+B1/2+B1**2/(8*(TAU-T))
    squared = Q(2*K, 2*K+1)*(Q(1, 2)+rate/(2*TAU))**2
    assert squared < TARGET**2
    return rate, squared


def domains():
    assert BASE % UNITS == 0 and UNITS % 2 == 0
    # The argument is symmetric under r <-> 1-r.
    return [((i*BASE//UNITS, (i+1)*BASE//UNITS), (0, BASE), (0, BASE//2))
            for i in range(UNITS)]


def certificate(workers=1):
    if not __debug__:
        raise RuntimeError("Run the certificate with Python assertions enabled")
    assert SCALE % TOTAL == 0
    rate, squared = gaussian_bound()
    channel()
    tasks = domains()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        answers = list(pool.map(certify_domain, tasks))
    assert [a[0] for a in answers] == domains()
    assert all(a[1] == 2*a[2]-1 and a[4] >= 0 for a in answers)
    return dict(K=K, S=str(S), T=str(T), tau=str(TAU), weight_sum=str(SUM),
                error=[str(B0), str(B1)], gaussian_error=str(EPS),
                rate_upper=str(rate), endpoint_squared_upper=str(squared),
                upper_target=str(TARGET), scale=SCALE, grid=BASE, workers=workers,
                visited=sum(a[1] for a in answers), leaves=sum(a[2] for a in answers),
                max_depth=max(a[3] for a in answers),
                minimum_scaled_margin=min(a[4] for a in answers), pieces=answers,
                convergence_proved=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(certificate(args.workers), indent=2))
