"""Independent arithmetic checks of the first generation of directed shuffles."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from functools import cache
from itertools import product

import pytest

from scripts import first_split_bound as fs


def test_pair_classes():
    # Integer numerators of the two child amplitudes, before division by sqrt(2).
    actual = Counter((abs(a+b), abs(a-b)) for a, b in product((-1, 0, 1), repeat=2))
    assert actual == {(0, 0): 1, (1, 1): 4, (2, 0): 2, (0, 2): 2}


def test_first_generation_multilinear_weights():
    for box in fs.domains():
        # Independent convex combination in each axis.
        mid = [(3*a+b)//4 for a, b in box]
        w = fs.probabilities(*mid)
        corners = [fs.probabilities(*point) for point in product(*box)]
        assert sum(w) == fs.TOTAL
        assert tuple(sum(3**(3-i.bit_count())*q[j] for i, q in enumerate(corners))
                     for j in range(4)) == tuple(64*x for x in w)
        p, y, r = mid
        assert (w[1]+2*w[2]+2*w[3])*fs.BASE == 2*p*fs.TOTAL
        assert fs.probabilities(p, y, fs.BASE-r) == (w[0], w[1], w[3], w[2])


def test_jensen_bounds():
    with localcontext() as ctx:
        ctx.prec = 65

        def entropy(x):
            p = D(x)/fs.TOTAL
            return -p*p.ln() if p else D(0)
        for l, u in [(0, fs.TOTAL), (0, 1), (1, 9), (10, fs.TOTAL//4),
                     (fs.TOTAL//2, fs.TOTAL), (fs.TOTAL-10, fs.TOTAL)]:
            for k in range(1, 16):
                h = D(k)/16
                gap = entropy(l+h*(u-l))-(1-h)*entropy(l)-h*entropy(u)
                assert gap <= D(fs.jensen(l, u))/fs.SCALE


def test_log_bounds_against_decimal():
    with localcontext() as ctx:
        ctx.prec = 65
        for j in range(fs.SCALE.bit_length()):
            for i in (-1, 0, 1, 105, 27771):
                x = max(1, min(fs.SCALE, (1 << j)+i))
                true = -(D(x)/fs.SCALE).ln()
                lo, hi = fs.neg_log(x)
                assert lo <= true*fs.SCALE <= hi
                lo, hi = fs.term(x)
                assert lo <= true*x <= hi


@cache
def gaussian(x):
    """Normal CDF by an all-positive series times exp(-x^2/2)."""
    if x < 0:
        return 1-gaussian(-x)
    pi = D("3.141592653589793238462643383279502884197169399375105820974944592307816")
    term = total = x
    for j in range(1, 340):
        term *= x*x/(2*j+1)
        total += term
    return D("0.5")+(-x*x/2).exp()*total/(2*pi).sqrt()


@cache
def distributions():
    rows = []
    for shift in map(D, ("0", "1.7", "-1.7", "3.4", "-3.4")):
        cdf = [D(0)]+[gaussian(D(k)/5-shift) for k in range(-30, 31)]+[D(1)]
        rows.append([v-u for u, v in zip(cdf, cdf[1:])])
    return rows


def test_all_cdf_intervals():
    with localcontext() as ctx:
        ctx.prec = 65
        for s in (0, 17, -17, 34, -34):
            for i in range(-30, 31):
                z = Q(2*i-s, 10)
                lo, hi = fs.cdf(z)
                assert lo <= gaussian(D(2*i-s)/10)*fs.SCALE <= hi


@pytest.mark.parametrize("j", range(8))
def test_information_without_reflection(j):
    # Use every output bin and the direct relative entropy formula.
    with localcontext() as ctx:
        ctx.prec = 65
        data = distributions()
        for k in range(10):
            p = (9701*j+2441*k) % fs.BASE
            r = (4457*j+11*k) % fs.BASE
            y = (8743*k+910*j) % fs.BASE
            if k == 0:
                p, r, y = fs.BASE, 8*j, 0
            _, z, u, v = fs.probabilities(p, y, r)
            for large in (u, v):
                mass = [D(t)/(2*fs.TOTAL) for t in
                        (2*(fs.TOTAL-z-large), z, z, large, large)]
                info = D(0)
                for column in zip(*data):
                    avg = sum(w*a for w, a in zip(mass, column))
                    info += sum(w*a*(a/avg).ln() for w, a in zip(mass, column) if w)
                bound = D(fs.information(z, large))/fs.SCALE
                assert 0 <= info-bound < D("0.000001") or abs(info-bound) < D("1e-50")


def test_noisy_amplitudes_and_final_rate():
    assert fs.S == 2*Q(17, 10)**2
    assert fs.K == 2**9
    rate = fs.EPS+fs.B0+fs.B1/2+fs.B1**2/(8*(fs.TAU-fs.T))
    assert rate == Q(509, 800000)
    squared = Q(1024, 1025)*(Q(1, 2)+rate/(2*fs.TAU))**2
    assert squared == Q(332716168579081, 1332090000000000)
    assert squared < fs.TARGET**2
