"""Integer lower bounds from NOTE_2026-12-16_MASKED_FIELDS, section 4.

All parameters are fractions.  The first three rows concern the absolute
score. The fourth also pays for adverse triangles in a minimizing host.
"""
from fractions import Fraction as Q
from math import isqrt

SCALE = 10**12
ROWS = (
    # p, v, z, cap on the triangle cost parameter, strict lower bound
    ("0.500", "0.857", "0.590", "0", "0.5715"),
    ("0.750", "0.710", "0.560", "0", "0.5030"),
    ("0.763", "0.703", "0.555", "0", "0.50005"),
    ("0.580", "0.764", "0.570", "0.236", "0.5020"),
)


def b_floor(x, d):
    """Floor of SCALE / sqrt(1-(x/d)^2)."""
    if not 0 <= x < d:
        raise ValueError("need 0 <= x/d < 1")
    return isqrt((SCALE * d)**2 // (d*d - x*x))


def root_floor(x):
    return Q(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)


def asin_lower(x, n):
    """Uniform left sum, only used away from 1."""
    d = x.denominator * n
    return x * sum(b_floor(x.numerator * j, d) for j in range(n)) / (n * SCALE)


def lower(row, n=2**17):
    p, v, z, cost, _ = map(Q, row)
    if not 0 < p < 1 or not 0 < z < v < 1 or cost < 0 or n < 1:
        raise ValueError("invalid parameters")
    # Use the same mesh for both terms.  The difference of the
    # integrands in D(z) is increasing since B' increases on [0,1).
    h = v - z
    a = (1-v).numerator * z.denominator * n
    b = z.numerator * (1-v).denominator
    d = (1-v).denominator * z.denominator * n
    shifted = sum(b_floor(a + b*j, d) for j in range(n))
    plain = sum(b_floor(b*j, d) + 1 for j in range(n))
    dz = asin_lower(1-v, n) + z * (shifted - p*plain) / (n*SCALE)
    slope_hi = (b_floor(a + b*n, d) + 1 - p*b_floor(b*n, d)) / SCALE
    if not dz > z * slope_hi:
        raise ArithmeticError("initial slope condition not certified")

    # Integrate on [z,v] with nodes v - h*(j/n)^4 and left endpoints.
    d = v.denominator * h.denominator * n**4
    base = v.numerator * (d // v.denominator)
    step = h.numerator * v.denominator
    total = 0
    for j in range(1, n+1):
        u = step * j**4
        delta = (p.denominator * b_floor(d-u, d)
                 - p.numerator * (b_floor(base-u, d) + 1))
        root = isqrt(delta * SCALE // p.denominator)
        total += (j**4 - (j-1)**4) * root
    integral = h * total / (SCALE * n**4)
    numerator = 2*(root_floor(z*dz) + integral) - cost*v*(root_floor(p) + Q(1, SCALE))
    if numerator <= 0:
        raise ArithmeticError("numerator must be positive for the pi bound")
    return numerator * Q(113, 355)


if __name__ == "__main__":
    for params in ROWS:
        value = lower(params)
        # Round down for display. The comparisons use the full rational.
        units = value * 10**8 // 1
        print(f"p={params[0]}  cost={params[3]}  lower >= {units // 10**8}.{units % 10**8:08d}")
        if value <= Q(params[-1]):
            raise SystemExit("claimed threshold not certified")
