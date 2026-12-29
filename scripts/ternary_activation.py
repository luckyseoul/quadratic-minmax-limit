"""Rational verification of the ternary activation draft. Run as a module.

Uses only the integer intervals and Gaussian routines of centered_fields.
No floating point or external files. The exploratory optimizer is not used.
"""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from math import isqrt
import json

from scripts.centered_fields import (
    GRID, I, PI, S, ceil_div, check, decay, exp_floor, normal_table, ratio,
)

T = (0, 0, 420, 660, 900, 1120, 1350, 1570, 1800, 2020, 2250, 2450)
L = ratio(37, 100)
C = 1 - L * L
N = 8192
WORKERS = 12


def coefficients(thresholds):
    """Integer weights multiplying exp(-A/z^2-B/(2-z^2)), in units 1/n^2."""
    terms = Counter()
    n = len(thresholds)
    for i, x in enumerate(thresholds):
        for j, y in enumerate(thresholds):
            a = (x - y)**2
            b = (x + y)**2
            terms[a, b] += n * (i == j) - 1
            terms[b, a] += n * (i + j == n - 1) - 1
    return tuple((a, b, m) for (a, b), m in terms.items() if m)


TERMS = coefficients(T)


def density(lo, hi):
    """Range of 2z K'(1-z^2) for z in [lo/S,hi/S], by separate factors."""
    check(0 <= lo <= hi < S, "z range")
    scale = 4 * GRID**2
    left = right = 0
    ylo, yhi = 2 * S**2 - hi**2, 2 * S**2 - lo**2
    for a, b, m in TERMS:
        # A/z^2 decreases, B/(2-z^2) increases. Allow the limit at z=0.
        if not hi and a:
            lower = upper = 0
        else:
            small = ((a * S**3 // (scale * hi**2)) if a else 0) + b * S**3 // (scale * yhi)
            upper = min(S, exp_floor(small) + 2)
            if not lo and a:
                lower = 0
            else:
                large = (ceil_div(a * S**3, scale * lo**2) if a else 0)
                large += ceil_div(b * S**3, scale * ylo)
                lower = max(0, exp_floor(large) - 2)
        left += m * (lower if m > 0 else upper)
        right += m * (upper if m > 0 else lower)
    den = PI * I(isqrt(ylo), isqrt(yhi) + 1) * len(T)**2
    return 2 * I(left, right) / den


def panel(i):
    lo = (L * i / N).lo
    hi = (L * (i + 1) / N).hi
    f = density(lo, hi)
    check(f.lo > 0, "positive derivative")
    return f, (2 * I(lo, hi) * f).sqrt()


def initial():
    check(tuple(sorted(T)) == T and all(t >= 0 for t in T), "ordered thresholds")
    table = normal_table()
    tails = [1 - table[t][0] for t in T]
    n = len(T)
    q = 2 * sum(table[t][1] for t in T) / n
    rho = 2 * sum(tails) / n
    second = 2 * sum((2 * i + 1) * u for i, u in enumerate(tails)) / (n * n)
    return q, rho, second


def ceiling():
    check(GRID == 1000, "normal mesh")
    x = ratio(17, 10)
    cdf, phi, _ = normal_table()[1700]
    mass = 2 * (1 - cdf)
    excess = 2 * phi - x * mass
    norm = ((1 + x * x) * mass - 2 * x * phi).sqrt()
    u, v = ratio(542, 1000), ratio(223, 1000)
    check((norm + x * excess / norm).lo > u.hi, "tail intercept")
    check((excess / norm).hi < v.lo, "tail slope")
    check((1 / (5 * PI.sqrt())).lo > ratio(1128, 10000).hi, "linear term")
    check((ratio(1, 3) - 1 / PI).sqrt().hi < ratio(123, 1000).lo, "residual")
    r, p, h = F(24, 25), F(9825, 10000), F(651, 1000)
    c, e = F(1128, 10000), F(123, 1000)
    a, b = F(542, 1000), F(223, 1000)
    constant = r / p + (1 - r) / h - r * p - (1 - r) * h
    A = -h - (p - h) * e / b
    B = (p - h) * (c + e * a) / b
    D = constant - (p - h) * c * a / b
    check(p > h > 0 and c > e / 2, "positive coefficients")
    check(A < 0 and 4 * A * D > B * B, "negative quadratic")
    check(F(4, 5) < p * p, "large residual branch")
    return {"tail_norm": norm.endpoints(), "tail_excess": excess.endpoints(),
            "quadratic_max": str(D - B * B / (4 * A)), "ceiling": str(p / 2)}


def certify():
    upper = ceiling()
    q, rho, second = initial()
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        values = list(pool.map(panel, range(N), chunksize=16))
    kc = rho - second - L * sum(b[0] for b in values) / N
    s = kc / C
    deriv = density(L.lo, L.hi) / (2 * L)
    check(0 < deriv.lo and deriv.hi < s.lo, "prefix variance is feasible")
    integral = L * sum(b[1] for b in values) / N
    value = q * ((C * kc).sqrt() + integral) / rho
    check(value.lo > ratio(4727, 10000).hi, "activation floor")
    check((q * q / (2 * rho)).lo > ratio(229, 1000).hi, "triangle floor")
    return {
        "units": "endpoints rounded outwards in multiples of 10^-22",
        "thresholds_in_thousandths": T, "panels": N, "workers": WORKERS,
        "intervals": {label: x.endpoints() for label, x in (
            ("q", q), ("rho", rho), ("mean_square", second),
            ("c", C), ("Kc", kc), ("s", s), ("Kprime_c", deriv),
            ("integral", integral), ("ratio", value),
            ("triangle", q * q / (2 * rho)))}, "ceiling": upper,
        "convergence_proved": False,
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
