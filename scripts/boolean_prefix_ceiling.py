"""Rational constants for the Boolean prefix bound in the activation note."""

from fractions import Fraction as F
import json

from scripts.centered_fields import GRID, PI, S, check, normal_table, ratio


def certify():
    # All capital letters refer to the upper quadratic of twice the payoff.
    check(GRID == 1000, "normal table grid")
    r, p, h = F(912, 1000), F(925, 1000), F(546, 1000)
    b, e, v = F(22627, 100000), F(10993, 100000), F(4208, 100000)
    c, u = F(16736, 100000), F(1503, 100000)
    x = ratio(121, 100)
    distribution, density, _ = normal_table()[1210]
    mass = 2 * (1 - distribution)
    excess = 2 * density - x * mass
    variance = mass - x * excess - mass * mass
    check(mass.lo > S * b > 0, "clipped tail mass")
    check(0 < excess.lo <= excess.hi < S * e, "clipped excess")
    check(0 < variance.lo <= variance.hi < S * v, "orthogonal clipping variance")
    check((ratio(88, 1000) / PI).lo > S * c * c, "rank slope")
    check((ratio(1, 3) - 1 / PI).hi < S * u, "rank residual")
    check(p > h > 0, "price order")
    A = r / p + (1 - r) / h - r * p - (1 - r) * h
    B = -2 * (p - h) * c
    C = p + (p - h)**2 * u / h
    check(A > 0, "first quadratic convex")
    end = e / b
    first = max(C, A * end**2 + B * end + C)
    A -= h * b * b / v
    B += 2 * h * b * e / v
    C -= h * e * e / v
    check(A < 0, "second quadratic concave")
    second = C - B**2 / (4 * A)
    check(max(first, second) < 2 * F(46832, 100000), "Boolean ceiling")
    return {
        "units": "intervals in multiples of 10^-22 and exact rational upper bounds",
        "mass": mass.endpoints(), "excess": excess.endpoints(),
        "variance": variance.endpoints(),
        "branch_one": str(first / 2), "branch_two": str(second / 2),
        "ceiling": "0.46832", "convergence_proved": False,
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
