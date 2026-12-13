"""Outward bounds for the scalar integral in NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.

Only integer and rational operations. No inputs from numerical optimization
are trusted. The rational threshold is a fixed feasible choice.
"""

from fractions import Fraction as Q
from math import isqrt

S = 10**64                   # interval endpoints are in units of 1/S
TOL = 10**22                 # stop only with a proved tail bound
N = 4096


def ceildiv(a, b):
    return -(-a // b)


def enclose(x):
    y = x * S
    return y.numerator // y.denominator, ceildiv(y.numerator, y.denominator)


def times(x, y):
    """Product of nonnegative intervals."""
    if min(x[0], y[0]) < 0:
        raise ValueError("negative factor")
    return x[0] * y[0] // S, ceildiv(x[1] * y[1], S)


def reciprocal(x):
    if x[0] <= 0:
        raise ValueError("nonpositive denominator")
    return S*S // x[1], ceildiv(S*S, x[0])


def normalizer():
    # Machin's formula and two consecutive alternating partial sums.
    def arctan(n):
        v = sum(Q((-1)**j, (2*j+1) * n**(2*j+1)) for j in range(64))
        return v, v + Q(1, 129 * n**129)
    a, b = arctan(5)
    c, d = arctan(239)
    lo = enclose(32*a - 8*d)[0]
    hi = enclose(32*b - 8*c)[1]
    return isqrt(S**3 // hi), isqrt(S**3 // lo) + 1


NORMALIZER = normalizer()


def positive_series(x, odd=False):
    """exp(x), or sum x^j / (2j+1)!! if odd. Ratios decrease."""
    if x < 0:
        raise ValueError("negative argument")
    num, den = x.numerator, x.denominator
    lo = hi = term_lo = term_hi = S
    k = 1
    while True:
        divisor = den * (2*k+1 if odd else k)
        term_lo = term_lo * num // divisor
        term_hi = ceildiv(term_hi * num, divisor)
        if 2*num <= divisor and term_hi <= TOL:
            return lo, hi + 2*term_hi
        lo += term_lo
        hi += term_hi
        k += 1


def normal(z):
    """Return intervals enclosing the standard normal CDF and density."""
    y = abs(z)
    if y >= 12:
        # Both the density and the upper tail are <= exp(-72) < 10^-30.
        unit = S // 10**30
        tail, density = (0, unit), (0, unit)
    else:
        density = times(NORMALIZER, reciprocal(positive_series(y*y/2)))
        delta = times(times(density, enclose(y)), positive_series(y*y, odd=True))
        tail = max(0, S//2 - delta[1]), S//2 - delta[0]
    if z <= 0:
        return tail, density
    return (S - tail[1], S - tail[0]), density


def lower(s):
    """Lower endpoint at time s^2 of sqrt(A) B, scaled by S."""
    t = s*s
    r = (341 + 1396*s + 847*t) / (1000 + 1403*s + 471*t)
    c = reciprocal(positive_series(r))
    a = r/s - s/2
    b = -r/s - s/2
    fa = normal(a)[0]
    fb, pb = normal(b)
    # Difference of normal CDFs is nonnegative by monotonicity.
    x = normal(-3*s/2)[0]
    y = normal(-3*s/2 - r/s)[0]
    diff = max(0, x[0] - y[1]), x[1] - y[0]
    A = (3 * times(positive_series(t), diff)[0] - normal(-s/2)[0][1]
         + 2 * times(c, fb)[0] - times(times(c, c), fa)[1])
    B = (times(c, fa)[0] + times(enclose(1 + r + t/2), fb)[0]
         - times(enclose(s), pb)[1])
    # The underlying expectations are nonnegative, even if cancellation
    # makes an interval straddle zero.
    return isqrt(max(0, A)*S) * max(0, B) // S


def main():
    if positive_series(Q(72))[0] <= 10**30 * S:
        raise ArithmeticError("density cutoff failed")
    total = sum((2*i - 1)*lower(Q(i, N)) for i in range(1, 6*N + 1))
    scale = S*N*N
    print("Intervals:", 6*N)
    print("Lower numerator:", total)
    print("Denominator:", scale)
    print("Downward decimal: 0.%012d" % (total * 10**12 // scale))
    if 10000*total <= 4071*scale:
        raise SystemExit("FAIL: lower sum did not clear 4071/10000")
    print("PASS: integral > 4071/10000")


if __name__ == "__main__":
    main()
