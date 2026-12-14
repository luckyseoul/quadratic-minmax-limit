"""Independent small checks for the Gaussian bound. No asymptotic claims."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product

import pytest

from scripts import centered_fields as c


def contains(box, x):
    return box.lo <= x * c.S <= box.hi


def test_signed_interval_arithmetic():
    for u, v in product(range(-3, 4), range(1, 5)):
        a, b = c.ratio(u, 7), c.ratio(v, 13)
        x, y = Fraction(u, 7), Fraction(v, 13)
        for box, target in ((a+b, x+y), (a-b, x-y), (a*b, x*y),
                            (b*a, y*x), (a/b, x/y), (-a/b, -x/y)):
            assert contains(box, target)
        assert b.sqrt().lo**2 <= y*c.S**2 <= b.sqrt().hi**2
    with pytest.raises(ArithmeticError):
        _ = 1 / c.I(-1, 1)


@pytest.mark.parametrize("j", [0, 1, 12, 288, 899, 1088, 1190])
def test_exponential_at_rationals(j):
    with localcontext() as ctx:
        ctx.prec = 55
        assert contains(c.decay(c.ratio(j, 17)), (-Decimal(j) / 17).exp())


def test_seed_integration():
    grid = list(range(-8, 9))
    for a, b in product(grid, repeat=2):
        # Seed midpoints, endpoints and image values scaled by 16.
        total = sum(-2*((16 if u < 2*b else -16)-2*b)
                    for u in range(-15, 16, 2) if u > 2*a)
        assert total == 4*(64-a*b-8*abs(a-b)) >= 0


def test_majorant_on_all_breakpoints():
    slopes = [Fraction(q-p, v-u) for p, q, u, v in
              zip(c.V, c.V[1:], c.U, c.U[1:])]
    changes = [slopes[0]] + [q-p for p, q in zip(slopes, slopes[1:])]
    at = [-1/slopes[0]] + [Fraction(x, 1000) for x in c.U[1:-1]]
    for (upper, lower), d, u in zip(c.majorant(), changes, at, strict=True):
        assert upper >= d*c.S > 0
        assert lower <= u*c.S
    for x, y in zip(c.U, c.V, strict=True):
        for sign in (-1, 1):
            a, b = Fraction(sign*x, 1000), Fraction(sign*y, 1000)
            cap = sum(d*max(0, a-u) for d, u in zip(changes, at))
            assert cap >= 1+b
            if a >= -Fraction(727, 1000):
                assert cap == 1+b


def test_normal_moments_and_hinges():
    table = c.normal_table()
    assert contains(c.PI, Fraction("3.14159265358979323846264338327950288"))
    assert contains(table[1000][0], Fraction("0.84134474606854294858523"))
    assert contains(c.moments(-1100, 1100)[1], 0)
    for v in (0, c.S//13, c.S, 3*c.S):
        for d in (0, 113, c.S//7, c.S, 11*c.S):
            assert c.pos_upper(d, v, table) - c.pos_upper(-d, v, table) == d
            assert c.pos_upper(-d, v, table) >= 0
    assert c.pos_upper(c.S, c.S, table) >= Fraction("1.08331547058768629") * c.S


def test_weights_and_first_moments():
    points = c.region()
    totals = [sum(m*(x, y, e, 1)[i] for x, y, m, e in points) for i in range(4)]
    # Direct integrals, avoiding the hat functions and the chord mesh.
    mass = first = energy = c.ratio(0)
    knots = (-600,) + c.U[1:]
    for i, (l, r) in enumerate(zip(knots, knots[1:])):
        u, v, w = c.moments(l, r)
        h, b = c.line(i)
        mass += (1-b)*u - h*v
        first += (1-b)*v - h*w
        energy += (1-b*b)*u - 2*h*b*v - h*h*w
    p, f, _ = c.moments(3000, 4500)
    for box, direct in zip(totals, (2*p*first, 2*f*mass, 2*p*energy, 2*p*mass)):
        assert max(box.lo, direct.lo) <= min(box.hi, direct.hi)
        assert box.hi - box.lo < c.S//10**9


def test_triangle_linear_terminal_at_order_four():
    # Linear polynomial R_i = U_i + Y_i where U_i has variance one.
    # Sum over independent Rademacher seeds to see the exact finite
    # mixed contribution and the tr(A^3) term for BOTH orientations.
    n = 4
    pairs = list(combinations(range(n), 2))
    for signs in product((-1, 1), repeat=len(pairs)):
        a = [[0]*n for _ in range(n)]
        for (i, j), s in zip(pairs, signs):
            a[i][j] = a[j][i] = s
        triangles = sum(a[i][j]*a[j][k]*a[i][k] for i, j, k in combinations(range(n), 3))
        for sign in (-1, 1):
            score = 0
            for seed in product((-1, 1), repeat=n):
                r = [2*seed[i] + sign*sum(a[i][j]*seed[j] for j in range(n))
                     for i in range(n)]
                score += sign*sum(a[i][j]*r[i]*r[j] for i, j in pairs)
            assert score == 2**n * (4*len(pairs) + 3*sign*triangles)
