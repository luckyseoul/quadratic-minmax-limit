"""Finite regression checks for the weak-coupling exact minimum drafts."""

from fractions import Fraction as Q

import numpy as np
from numpy.linalg import eigvalsh, inv, norm, solve
import pytest

diag = np.diag


def off(a):
    return a - diag(diag(a))


def test_boundary_constants():
    ell, a, b = Q(3, 2), Q(11, 20), Q(1, 20)
    assert ell-a-(1+ell)*a*a > Q(19, 100)
    assert b-(1+ell)*b*b > 0
    assert (1+ell)/2*(a+b) == Q(3, 4)
    assert Q(3, 1000)/(Q(64, 100)*Q(65, 100)) < Q(8, 1000)
    assert Q(50, 100)+Q(16, 1000) < a
    assert Q(1, 100)+Q(16, 1000) < b


@pytest.mark.parametrize("n,seed", [(52, 204), (83, 54), (125, 122), (152, 301)])
def test_negative_interactions(n, seed):
    # A dense row of correlations in a direction with a large negative eigenvalue.
    rng = np.random.default_rng(seed)
    v = 1-rng.uniform(-.93, .93, n)**2
    m = np.sqrt(1-v)*rng.choice([-1, 1], n)
    x = rng.choice([-1, 1], n)/np.sqrt(n)
    J = off(-.535*np.outer(x, x))
    T = J.copy()
    R = diag(1/v)
    for _ in range(12):
        C = inv(R-T)
        # Newton correction using derivative of diag(C) w.r.t. diag(T).
        T += diag(solve(C*C, v-diag(C)))
    assert norm(diag(C)-v) < 1e-13
    B = off(C)/np.outer(v, v)
    G = B*B
    I = np.eye(n)
    V = diag(v)
    Z = I + B@V
    P = solve(I+G@V@V, G)
    ell = 1.5
    L = ell*I
    for _ in range(22):
        H = 4*diag(m)@L@diag(m)@V
        D = (H*B)@B - ((H@P)*Z)@Z.T
        L = ell*I + off((1+ell*(v[:, None]+v)-4*np.outer(m, m)*L)*B-D-D.T)
    assert eigvalsh(L)[0] > 0
    main = ell*I + B + ell*(V@B + B@V)
    assert norm(inv(C)@V@main@V@inv(C) - (ell*I + T - T@(V+ell*V@V)@T)) < 1e-11
    W = V@L@V
    corr = (I-V@P@V) @ (4*diag(m)@L@diag(m)) @ (I-V@P@V).T
    change = -off(inv(C)@W@inv(C)+B*corr)
    assert x@change@x > 0
    assert np.max(diag(J@change)) < 0
    # Direct variance of the linear part of the tangent in B.
    var = np.zeros_like(B)
    for y in np.linalg.cholesky(W).T:
        w = -2*m*y
        tangent = B@diag(w)@B - Z@diag(P@w)@Z.T
        var += tangent*tangent
    assert np.sum(abs(B)*var) < (abs(B)**3).sum()/3


@pytest.mark.parametrize("b", [0., 1e-5, .002, .00499])
def test_scalar_determinant_gap(b):
    d = (1+np.sqrt(1+4*b*b))/2
    def k(x):
        def fn(y):
            z = 1/(d-np.clip(y, -.5, .75))
            return (y-d)*z + np.log(z)
        return (fn(x)+fn(-x))/2
    grid = np.r_[np.linspace(0, 1.1, 1801), .5, .75, b, .01]
    s = grid**2-b*b
    assert np.min(k(grid) - k(b) - s/(2*d) - .05*s*s) >= -1e-14
    assert abs((k(b)+d)/2 - ((d-1)/2 - np.log(d)/4)) < 1e-14


@pytest.mark.parametrize("seed", range(5))
def test_conditional_gaussian_decoder(seed):
    n = 30
    rng = np.random.default_rng(seed)
    W = np.eye(n) + .02*off(rng.normal(size=(n, n)))
    W = (W+W.T)/2
    U = rng.normal(size=(n, 4))/np.sqrt(n)
    Z = W+U@U.T
    A = U.T@inv(Z)
    D0 = np.eye(4)-A@U
    logdet = lambda x: np.linalg.slogdet(x)[1]
    np.testing.assert_allclose(inv(D0), np.eye(4)+U.T@inv(W)@U, atol=1e-12)
    np.testing.assert_allclose(logdet(Z)-logdet(W), -logdet(D0), atol=1e-12)
    cov = np.block([[np.eye(4), U.T], [U, Z]])
    reg = np.hstack([np.eye(4), -A])
    np.testing.assert_allclose(reg@cov@reg.T, D0, atol=1e-12)


@pytest.mark.parametrize("b", [.0008, .004, .009])
def test_remainder_identity(b):
    d = (1+np.sqrt(1+4*b*b))/2
    x = np.linspace(-1.1, 1.1, 161)
    u = np.clip(x, -.5, .01)
    y = (u*u-b*b)/(d*(d-u))+(u-x)/d
    np.testing.assert_allclose(1/(d-u)-1-x/d, y, atol=1e-15)
    assert np.all(abs(y-(x*x-b*b)/d**2) <= 1e5*abs(x)*abs(x*x-b*b)+1e-15)


@pytest.mark.parametrize("t", [0, .01, .32, .91, 1])
def test_uniform_block_upper(t):
    # The size-six witness from CORE, before the missing matching is filled.
    x = np.arange(5)
    a = np.ones((6, 6))
    a[1:, 1:] = 2*np.isin((x[:, None]-x)%5, [1, 4])-1
    C = off(a)/np.sqrt(5)
    wz = np.sqrt(2-t)
    U = np.array([[wz, np.sqrt(t)], [np.sqrt(t), -wz]])/np.sqrt(2)
    M = np.kron(U, C)
    np.testing.assert_allclose(M@M, np.eye(12), atol=1e-15)
    b = .03
    d = (1+np.sqrt(1+4*b*b))/2
    B = b/d*M
    K = inv(np.eye(12)+B)
    np.testing.assert_allclose(K, d*np.eye(12)-b*M, atol=1e-15)
    p = (b*np.sum(M*B)+np.linalg.slogdet(np.eye(12)+B)[1])/2
    assert abs(p/12 - ((d-1)/2-np.log(d)/4)) < 1e-14
