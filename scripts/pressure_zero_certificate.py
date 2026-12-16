"""Enclose the first zero of Psi using Arb bounds on two winding numbers.

Run with python-flint. See NOTE_2026-12-16_PRESSURE_RADIUS.md section 7.
"""
import json
from pathlib import Path
import sys

from flint import acb, acb_poly, arb, ctx, __version__


def polynomial():
    """First 300 coefficients of Psi(z)/Psi(0), with a tail on |z| <= 5."""
    a = [arb(1), arb(3).sqrt() * arb("0.75").gamma() / arb("0.25").gamma()]
    for k in range(300):
        a.append(a[k] * (3 + 6*k) / (4 * (k+1) * (k+2)))
    # For k >= 300 the ratio at radius 5 is <= 37.5/(k+1) < 1/8.
    err = (a[300] + 5*a[301]) * 5**300 * 8/7
    assert 0 < err < arb("1e-60")
    p = acb_poly(a[:300])
    # At radius 2, coefficients of the derivative have ratio (k+2)/k
    # times that of the function, hence still < 1/8 for k >= 300.
    # On Re z <= 2 the integral gives |Psi'(z)| <= Psi'(2).
    derivative = p.derivative()(2).real + (
        300*a[300] + 2*301*a[301]) * 2**299 * 8/7
    assert 0 < derivative < 64
    return p, err, derivative


def winding(p, err, derivative, left, right, bottom, top):
    """Certified counterclockwise polygonal count, with adaptive edge lengths."""
    assert 0 <= left < right <= 2 and 0 <= bottom < top <= 4
    vertices = [acb(x, y) for x, y in (
        (left, bottom), (right, bottom), (right, top), (left, top))]
    rotation = acb(1, 1)
    count = 0
    pieces = 0
    greatest_depth = 0
    for j, z in enumerate(vertices):
        w = vertices[(j+1) % 4]
        stack = [(z, w, 0)]
        while stack:
            a, b, depth = stack.pop()
            assert depth < 160
            va, vb = p(a), p(b)
            # The true curve and the line between polynomial endpoints
            # belong to the same disk about p(a). Both avoid zero.
            radius = derivative * abs(b-a) + err
            if not radius < abs(va):
                middle = (a+b)/2
                stack.extend([(a, middle, depth+1), (middle, b, depth+1)])
                continue
            assert abs(vb-va) <= radius or abs(vb-va) < abs(va)
            x, y = rotation*va, rotation*vb
            assert (x.imag > 0 or x.imag < 0) and (y.imag > 0 or y.imag < 0)
            if (x.imag < 0) != (y.imag < 0):
                cross = x.real*y.imag - x.imag*y.real
                assert cross > 0 or cross < 0
                if x.imag < 0 and cross > 0:
                    count += 1
                elif x.imag > 0 and cross < 0:
                    count -= 1
            pieces += 1
            greatest_depth = max(depth, greatest_depth)
    return dict(count=count, pieces=pieces, maximum_depth=greatest_depth)


def main(output):
    if not __debug__:
        raise RuntimeError("certification requires assertions")
    ctx.prec = 384
    p, err, derivative = polynomial()
    outer = winding(p, err, derivative, arb(0), arb(7)/4, arb(0), arb(4))
    assert outer["count"] == 1
    # Newton steps choose the center only. The inner winding test verifies it.
    z = acb("1.723503033888", "1.851037955019")
    dp = p.derivative()
    for _ in range(5):
        z = (z-p(z)/dp(z)).mid()
    scale = 10**30
    x = int((scale*z.real).floor().unique_fmpz())
    y = int((scale*z.imag).floor().unique_fmpz())
    small = winding(p, err, derivative, arb(x)/scale, arb(x+1)/scale,
                    arb(y)/scale, arb(y+1)/scale)
    assert small["count"] == 1
    result = {
        "schema": "qml_first_pressure_zero_v1", "convergence_proved": False,
        "bits": ctx.prec, "flint": __version__, "python": sys.version.split()[0],
        "absolute_tail_bound": "1e-60", "derivative_bound": 64,
        "outer": {**outer, "rectangle": ["0", "7/4", "0", "4"]},
        "inner": {**small, "grid_denominator": scale,
                  "real_numerators": [x, x+1], "imag_numerators": [y, y+1]},
    }
    with Path(output).open("x") as dst:
        json.dump(result, dst, sort_keys=True, indent=2)
        dst.write("\n")
    print(result)


if __name__ == "__main__":
    main(sys.argv[1])
