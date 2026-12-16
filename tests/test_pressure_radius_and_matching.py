"""Cross-checks of the radius and matching notes, independent of their proofs."""
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import comb, lcm, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import root


def walsh(a):
    """Unnormalized integer Walsh transform on the whole sign cube."""
    a = a.copy()
    shift = 1
    while shift < len(a):
        for k in range(len(a)):
            if (k & shift) == 0:
                a[k], a[k+shift] = a[k]+a[k+shift], a[k]-a[k+shift]
        shift *= 2
    return a


@pytest.mark.parametrize("n,k,bad", [
    (5, 1, [0, 2, 9, 32, 63, 555, 749]),
    (5, 2, [0, 35, 1023, 169]),
    (6, 2, [115, 390, 4, 3333, 299, 12345]),
    (6, 3, [0, 1, 2, 8, 20, 1111, 2100, 31275]),
    (6, 4, [11, 12346, 18091]),
])
def test_matching_exact(n, k, bad):
    m = comb(n, 2)
    size = 1 << m
    low = [i.bit_count() <= k for i in range(size)]
    q = Q(len(bad)*sum(low), size)
    assert q <= Q(1, 4)
    kernel = walsh(low)
    # Solve f|B = 1 + T_B f|B by elimination over the rationals.
    rows = [[Q(int(i == j)) - Q(kernel[i ^ j], size)
             for j in bad] + [Q(1)] for i in bad]
    for i, row in enumerate(rows):
        rows[i] = [x/row[i] for x in row]
        for j, other in enumerate(rows):
            if i != j:
                rows[j] = [x-other[i]*y for x, y in zip(other, rows[i])]
    weights = [r[-1] for r in rows]
    scale = lcm(*(w.denominator for w in weights))*size
    values = [int(w*scale/size) for w in weights]
    density = [scale+sum(v*kernel[i ^ j] for v, j in zip(values, bad))
               for i in range(size)]
    assert [density[i] for i in bad] == [scale*w for w in weights]
    assert min(density) >= scale*(1-2*q)
    assert max(density) <= scale*(1+2*q)
    # Remove the event, then take a rational mixture of weight 1/101.
    for i in bad:
        density[i] = 0
    density = [100*x + scale for x in density]
    spectrum = walsh(density)
    assert min(density) == scale
    assert spectrum[0] == 101*scale*size
    assert all(not x for i, x in enumerate(spectrum) if i and low[i])
    edges = list(combinations(range(n), 2))
    for x in list(product((-1, 1), repeat=n))[:3]:
        mask = sum(1 << j for j, (a, b) in enumerate(edges) if x[a] != x[b])
        for order in range(1, k+1):
            assert sum((v-101*scale)*(m-2*(i ^ mask).bit_count())**order
                       for i, v in enumerate(density)) == 0


def first_zero():
    f = Path(__file__).resolve().parents[1]/"evidence"/"pressure_radius_20261216"/"interval.json"
    data = json.loads(f.read_text())["inner"]
    return complex(data["real_numerators"][0]/data["grid_denominator"],
                   data["imag_numerators"][0]/data["grid_denominator"])


def psi(z):
    def integrand(y):
        return np.exp(z*y*y/2 - y**4/12)*sqrt(2/pi)
    return quad(integrand, 0, 9, complex_func=True, epsabs=1e-12, epsrel=1e-12)[0]


def test_integral():
    z = first_zero()
    assert abs(psi(z)) < 3e-13
    assert abs(psi(z+1e-5)-psi(z-1e-5)) > 1e-5


@pytest.mark.parametrize("n", [256, 1024, 4096, 16384, 65536, 262144])
def test_first_spin_zero(n):
    # Full binomial spin sum, using symmetric log probability ratios from the mode.
    j = np.arange(1, n//2 + 1, dtype=float)
    lp = np.r_[0, np.cumsum(np.log((n/2-j+1)/(n/2+j)))]
    lp[1:] += np.log(2.)
    lp -= np.log(np.exp(lp).sum())
    q = np.arange(0, n+1, 2, dtype=float)**2/(2*n) - .5

    def fun(u):
        t = 1 + complex(*u)/sqrt(n)
        w = np.exp(lp+t*q).sum()/n**.25
        return w.real, w.imag

    z = first_zero()
    r = root(fun, [z.real, z.imag], tol=1e-10)
    assert r.success and np.linalg.norm(r.fun) < 1e-10
    assert abs(complex(*r.x)-z) < 12/sqrt(n)


@pytest.mark.parametrize("n", [4, 5, 6])
@pytest.mark.parametrize("t", [0.37+0.85j, 1.12, 0.95-0.6j])
def test_signed_spin_sum_second_moment(n, t):
    edges = list(combinations(range(n), 2))
    m = len(edges)
    signs = np.array(list(product((-1, 1), repeat=m)), dtype=float)
    x = np.array(list(product((-1, 1), repeat=n)))
    pairs = np.array([x[:, i]*x[:, j] for i, j in edges])
    r = np.exp((t/n)*(signs@pairs)).mean(axis=1)/np.cosh(t/n)**m
    # Even subgraphs by a separate parity computation.
    incidence = np.array([[int(i in e) for i in range(n)] for e in edges])
    selected = (signs < 0).astype(int)
    ok = np.all(selected@incidence % 2 == 0, axis=1)
    w = abs(np.tanh(t/n))**2
    assert abs(r.mean()-1) < 3e-14
    assert abs((abs(r-1)**2).mean()-((w**selected[ok].sum(axis=1)).sum()-1)) < 5e-14


@pytest.mark.parametrize("m", [0.35-0.2j, -1.03+0.1j, 0j, 1.2j])
def test_complex_moment_lift(m):
    # Discrete quadrature on the circle, exact for the truncated Fourier series.
    unit = np.exp((2j*np.pi/128)*np.arange(128))
    z = 5*unit
    density = np.ones(128)
    for k in range(1, 26):
        density += 2*np.real((m if k % 2 else 1)/z**k)
    assert np.all(density > 0)
    for k in range(10):
        assert abs((density*z**k).mean()-(m if k % 2 else 1)) < 4e-9


@pytest.mark.parametrize("n", [64, 128, 256, 512, 1024])
@pytest.mark.parametrize("theta", [0, -pi/10, pi/10])
def test_rotated_integral_against_spins(n, theta):
    # All signs positive except for a fixed group with all internal signs reversed.
    k = 4
    t = 1+(0.4+0.8j)/sqrt(n)
    a = np.arange(-k, k+1, 2, dtype=float)
    b = np.arange(-(n-k), n-k+1, 2, dtype=float)
    pa = np.array([comb(k, i)/2**k for i in range(k+1)])
    pb = np.array([comb(n-k, i)/2**(n-k) for i in range(n-k+1)])
    q = ((a[:, None]+b)**2-n)/2 - (a[:, None]**2-k)
    spin = pa@np.exp((t/n)*q)@pb

    def integrand(r):
        y = np.exp(1j*theta)*r*n**.25
        factor = pa @ np.exp(y*a/sqrt(n)-(t/n)*(a*a-k))
        exponent = -t/2-y*y/(2*t)+(n-k)*np.log(np.cosh(y/sqrt(n)))
        return np.exp(exponent+1j*theta)*factor*n**.25*np.sqrt(2/(pi*t))

    value = quad(integrand, 0, 16, complex_func=True, epsabs=2e-11, epsrel=2e-11)[0]
    assert abs(value-spin) < 2e-9
