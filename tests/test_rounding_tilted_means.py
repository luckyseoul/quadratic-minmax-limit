"""Quadrature checks for DESIGN_BEFORE_NOISE and ROUNDING_TILTED_MEANS.

Use two active edges and a nonuniform law. The tests reconstruct the
full Hessian both from residual covariances and by differences of
the gradients at separately optimized tilts.
"""

from itertools import product

import numpy as np
from numpy.linalg import norm, solve, eigvalsh
from numpy.polynomial.hermite import hermgauss
import pytest


def grid(n):
    g, wt = hermgauss(n)
    ij = np.array(list(product(range(n), repeat=2)))
    return g[ij]*np.sqrt(2.), np.log(wt[ij].prod(1)/np.pi)


BASE, LW = grid(42)
CUBE = np.array(list(product([-1., 1.], repeat=2)))
LAWS = (CUBE, CUBE*[.8, .4]+[.18, -.24], CUBE[:, [0, 0]])
PRIOR = np.log([.31, .28, .04, .37])


def law(x, v, p, spins, constrained=True):
    g = np.sqrt(v)*BASE
    raw = (g+x)@spins.T+PRIOR
    logz = np.logaddexp.reduce(raw, axis=1)
    probs = np.exp(raw-logz[:, None])
    rates = probs@spins
    z = np.zeros(2)
    for _ in range(20):
        lw = LW+p*(g@z-logz)
        m = np.logaddexp.reduce(lw)
        q = np.exp(lw-m)
        mu = q@g
        c = (g.T*q)@g-np.outer(mu, mu)
        if not constrained or norm(mu) < 2.e-15:
            return -m/p, q, c, mu, g, rates, probs, logz
        z -= solve(c, mu)/p
    raise AssertionError("the integrator failed to find the tilt")


def mean_cov(q, a):
    bar = q@a
    return bar, (a.T*q)@a-np.outer(bar, bar)


def derivatives(x, v, p, spins):
    _, q, c, mu, g, gamma, probs, _ = law(x, v, p, spins)
    assert norm(mu) < 3.e-15
    r, cov = mean_cov(q, gamma)
    d = gamma-r
    yy = spins[None, :, :]-gamma[:, None, :]
    def gram(a, b):
        return np.einsum('nb,nbi,nbj->nij', probs, a, b)
    def avg(t):
        return np.einsum('n,nij->ij', q, t)
    def residual(y):
        return y-q@y-g@solve(c, (g.T*q)@y)
    J = gram(yy, yy)
    u = np.diagonal(J, axis1=1, axis2=2)
    H = avg(J)-p*cov
    h = u-p*d*d
    rg = residual(gamma)
    rh = residual(h)
    K = avg(J)-p*(rg.T*q)@rg
    Lijj = gram(yy, yy**2)
    Liijj = gram(yy**2, yy**2)-u[:, :, None]*u[:, None, :]-2*J*J
    col, row = d[:, None, :], d[:, :, None]
    M = (avg(Lijj-2*p*col*J)-p*(rg.T*q)@rh)/2
    N = (avg(Liijj-2*p*(row*Lijj+col*Lijj.transpose(0, 2, 1)+J*J)
             +4*p*p*row*col*J)-p*(rh.T*q)@rh)/4
    return np.r_[r, np.diag(H)/2], np.block([[K, M], [M.T, N]]), c, H


X = np.array([-.132, .214])
V = np.array([.0253, .0412])


@pytest.mark.parametrize("spins", LAWS)
@pytest.mark.parametrize("p", [.26, 1.6, 7., 13.])
def test_projection_and_trace(spins, p):
    x, v = X, V
    grad, hessian, c, H = derivatives(x, v, p, spins)
    K = hessian[:2, :2]
    assert eigvalsh(H).min() > -1e-12
    assert eigvalsh(K-H).min() > -1e-12
    assert eigvalsh(np.diag(v)-c).min() > -1e-12
    assert norm(c@K-np.diag(v)@H) < 2e-12
    assert norm(np.diag(c)-v+p*v**2*np.diag(H)) < 2e-12
    assert np.min(np.diag(c)-v/(1+p*v)) > 0
    assert abs(np.trace(c@K)-np.diag(c)@np.diag(H)
               -p*np.sum(v**2*np.diag(H)**2)) < 3e-12
    delta = 1e-5
    for e in np.eye(4)*delta:
        def at(t):
            return derivatives(x+t*e[:2], v+t*e[2:], p, spins)[0]
        num = (at(-2)-8*at(-1)+8*at(1)-at(2))/(12*delta)
        assert norm(num-hessian@(e/delta)) < 2e-7
    mat = np.vstack((np.eye(2), -2*np.diag(x)))
    free = mat.T@hessian@mat-np.diag(np.diag(H))
    def val(dx):
        return law(x+dx, v-2*x*dx-dx*dx, p, spins)[0]
    for u in (np.array([.5, .1]), np.array([-1., 1.])):
        d = u*.0006
        assert abs((val(d)-val(-d))/2-grad@mat@d) < 1e-8
        assert abs((val(d)-2*val(0*d)+val(-d))/.0006**2-u@free@u) < 5e-5


@pytest.mark.parametrize("p", [.08, .51, 2.5, 6.])
def test_entropy_rebate(p):
    x, v, t = X, V, .37
    w2 = v/t
    def branch(s, k):
        return law(x*np.sqrt((1-s)/(1-t)), s*w2, k/s, CUBE, False)
    k = p*t
    F, q, c, mu, g, gamma, prob, logz = branch(t, k)
    r, cov = mean_cov(q, gamma)
    D = p*(F-q@logz)
    D0 = D-.5*np.sum(mu**2/v)
    assert D0 > 0 and norm(mu+p*v*r) < 1e-13
    h = 1-r*r-(1+p)*np.diag(cov)
    slope = .5*(w2@h-x@r/(1-t))+D0/k
    ds = 1e-5
    assert abs(slope-(branch(t+ds, k)[0]-branch(t-ds, k)[0])/(2*ds)) < 2e-8


def test_group_clipping():
    m = 16
    n = m*m
    group = np.arange(n)//m
    i, j = np.triu_indices(n, 1)
    y = (group[i] == group[j])/m
    assert np.sum(y) == (n-m)/2
    assert np.mean((m*y)**2) == (m-1)/(n-1)
