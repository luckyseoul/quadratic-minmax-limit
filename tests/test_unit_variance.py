"""Independent small checks for the unit-variance pressure comparison."""

from fractions import Fraction
from itertools import combinations, product
from math import factorial, log, sqrt

import numpy as np
import pytest


def signing(n, mask):
    a = np.zeros((n, n), dtype=int)
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        a[i, j] = a[j, i] = 1 - 2 * ((mask >> k) & 1)
    return a


def conference6():
    a = signing(6, 0)
    for i in range(5):
        a[i + 1, (i + 1) % 5 + 1] = -1
        a[(i + 1) % 5 + 1, i + 1] = -1
    return a


def curve(b):
    d = (1 + sqrt(1 + 4*b*b))/2
    t = b/d
    return d, t, b*t/2 + log(1-t*t)/4


def solve(m, beta):
    """Cyclic diagonal updates via a scalar Schur complement."""
    n = len(m)
    k = (1 + abs(beta)*np.linalg.norm(m, np.inf))*np.eye(n) - beta*m
    for _ in range(1500):
        for i in range(n):
            keep = np.arange(n) != i
            row = k[i, keep]
            minor = k[keep][:, keep]
            k[i, i] = 1 + row @ np.linalg.solve(minor, row)
        c = np.linalg.inv(k)
        if np.max(abs(np.diag(c)-1)) < 2e-13:
            assert np.linalg.eigvalsh(k).min() > 0
            g = (beta*np.trace(m @ c) + np.linalg.slogdet(c)[1])/2
            return k, c, g
    raise AssertionError("failed to attain unit variances")


@pytest.mark.parametrize("n,mask", [(3, 0), (4, 2), (5, 53), (6, 314),
                                    (7, 127519), (8, 12345678)])
@pytest.mark.parametrize("b", [0.19, 1.75])
def test_exact_decomposition(n, mask, b):
    m = signing(n, mask) / sqrt(n-1)
    if n == 7:
        # A sparse weighted example with identical row norms.
        shift = np.roll(np.eye(n), 1, axis=1)
        m = (shift + shift.T)/sqrt(2)
    d, t, r = curve(b)
    x = np.array(list(product([-1, 1], repeat=n)))
    q = ((x @ m)*x).sum(axis=1)/2
    sol = [solve(m, s*b) for s in (1, -1)]
    (kp, cp, gp), (km, cm, gm) = sol
    diag = (kp+km)/2
    h = (kp-km)/2
    di = np.diag(diag)
    schur = diag - h @ np.linalg.solve(diag, h)
    inv = np.linalg.inv(schur)
    np.testing.assert_allclose(inv, (cp+cm)/2, atol=1e-11)
    delta = schur - np.eye(n)
    errors = [np.trace(delta @ inv @ delta), (np.diag(h)**2/di).sum(),
              t*t*((di-d)**2/di).sum()]
    assert min(errors) >= -1e-12
    lhs = (1+t*t)*(sum(di)-n*d)
    assert lhs == pytest.approx(sum(errors), abs=1e-10)
    slope = np.trace(m @ (cp-cm))/4
    assert slope-n*t/2 == pytest.approx(sum(errors)/(2*b*(1+t*t)), abs=1e-10)
    assert (gp+gm)/2 > n*r
    # Compare the cube density ratio with direct spin enumeration.
    logs = []
    for s, (k, c, g) in zip((1, -1), sol):
        u = ((x @ (np.eye(n)-k))*x).sum(axis=1)/2
        rho = np.log(np.exp(u).mean())-np.linalg.slogdet(c)[1]/2
        logs.append(g+rho)
        assert logs[-1] == pytest.approx(log(np.exp(s*b*q).mean()), abs=1e-10)
    recovered = sum(logs)/2 + log(np.cosh((logs[0]-logs[1])/2))
    assert recovered == pytest.approx(log(np.cosh(b*q).mean()), abs=1e-10)


@pytest.mark.parametrize("b", [0.05, 0.4, 2, 240/31])
def test_flat_exact_solution(b):
    m = conference6()/sqrt(5)
    d, t, r = curve(b)
    for s in (-1, 1):
        k, c, g = solve(m, s*b)
        np.testing.assert_allclose(c, np.eye(6) + s*t*m, atol=1e-10)
        np.testing.assert_allclose(k, d*np.eye(6) - s*b*m, atol=1e-10)
        assert g == pytest.approx(6*r, abs=1e-10)


def test_exact_flat_correction_signs():
    # Verify the two signs without evaluating a small floating difference.
    a = conference6()
    np.testing.assert_array_equal(a @ a, 5*np.eye(6, dtype=int))
    x = np.array(list(product([-1, 1], repeat=6)))
    raw = ((x @ a)*x).sum(axis=1)
    assert np.all(raw % 2 == 0)
    q = [int(v)//2 for v in raw]
    assert (min(q), max(q)) == (-5, 5)
    moments = [Fraction(sum(v**k for v in q), len(q)) for k in range(5)]
    assert moments[1] == moments[3] == 0
    z4 = (moments[4] - 3*moments[2]**2)/(factorial(4)*5**2)
    r4 = Fraction(-1, 8)
    assert z4 - 6*r4 == Fraction(6, 12*5)
    t = Fraction(15, 16)
    b = t/(1-t*t)
    assert b == Fraction(240, 31)
    assert (b*max(q)/6)**2 < 3**2 * 5
    assert sum(Fraction(5, 2)**k/factorial(k) for k in range(4)) > 1/(1-t*t)
    assert b*t/2 - Fraction(5, 8) > 3
