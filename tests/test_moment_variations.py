"""Check the two moment variations against Taylor coefficients from raw data."""

from itertools import product

import numpy as np
from numpy.linalg import inv, norm, solve
import pytest
from scipy.special import logsumexp

diag = np.diag


def off(x):
    return x - diag(diag(x))


def moments(m, R):
    C = R - np.outer(m, m)
    v = diag(C)
    T = diag(1/v) - inv(C)
    B = off(C) / np.outer(v, v)
    h, J = np.arctanh(m) - T @ m, off(T)
    q = (1+m)/2
    H = -np.sum(q*np.log(q) + (1-q)*np.log(1-q))
    H += (np.linalg.slogdet(C)[1] - np.log(v).sum()) / 2
    return B, T, h, J, H, H + h@m + np.sum(J*R)/2


def sample(seed, n=6):
    rnd = np.random.default_rng(seed)
    m = rnd.uniform(-0.86, 0.86, n)
    u = rnd.normal(size=(n, n))
    B = off(u + u.T)
    B *= .027/norm(B, 2)
    v = 1-m*m
    V = diag(v)
    C = V + V@B@V
    R = C + np.outer(m, m)
    return m, B, V, C, R


def prepare(m, B, V):
    n = len(m)
    r = norm(B, 2)
    G = B*B
    Z = np.eye(n) + B@V
    P = solve(np.eye(n)+G@V@V, G)
    E = -2*diag(m)@P@diag(m)
    L = 4*r*np.eye(n)
    for _ in range(30):
        H = 4*diag(m)@L@diag(m)@V
        D = (H*B)@B - ((H@P)*Z)@Z.T
        a = diag(L@V)
        L = 4*r*np.eye(n) + off(B*(1+a[:, None]+a-4*np.outer(m, m)*L)-D-D.T)
    assert np.linalg.eigvalsh(L).min() > r
    return L, E, P, Z, G


def spins(h, J):
    x = np.array(list(product((-1, 1), repeat=len(h))))
    v = x@h + np.sum(x*(x@J), axis=1)/2
    p = logsumexp(v)
    return p, np.exp(v-p)@x


def coordinates(m, R):
    B, T, h, J, H, F = moments(m, R)
    p, _ = spins(h, J)
    return np.r_[B.ravel(), T.ravel(), h, J.ravel(), H, p-F]


def change(m, R, tangent, dm, dR):
    center = coordinates(m, R)
    def estimate(dt):
        ans = np.zeros_like(center)
        for y, Y in tangent:
            for sign in (-1, 1):
                step = sign * dt * np.sqrt(len(tangent))
                ans += coordinates(m+step*y+dt**2*dm, R+step*Y+dt**2*dR) - center
        return ans / (2*len(tangent)*dt**2)
    # Eliminate the leading finite step error.
    return (4*estimate(.002) - estimate(.004)) / 3


@pytest.mark.parametrize("seed", range(8))
def test_both_variations(seed):
    m, B, V, C, R = sample(seed)
    n = len(m)
    L, E, P, Z, G = prepare(m, B, V)
    k = inv(C)
    u = inv(k+E)
    W = V@L@V
    lam = (k+E)@W@(k+E)
    tangent = []
    original = moments(m, R)
    for y in np.linalg.cholesky(W).T:
        w = -2*m*y
        z = C@diag(solve(C*C, w))@C
        Y = off(z + np.outer(m, y)+np.outer(y, m))
        tangent.append((y, Y))
        dt = 0.0001
        dB, dT, dh, dJ, dH, dF = (
            (a-b)/(2*dt) for a, b in zip(moments(m+dt*y, R+dt*Y),
                                         moments(m-dt*y, R-dt*Y)))
        assert norm(dJ) < 2e-9
        assert norm(dT + diag(P@w)) < 2e-9
        assert norm(dh - (k+E)@y) < 2e-8
        assert norm(dB - B@diag(w)@B + Z@diag(P@w)@Z.T) < 2e-9
        assert abs(dH + original[2]@y + np.sum(original[3]*Y)/2) < 2e-8
        assert abs(dF - dh@m) < 2e-8
    r0 = change(m, R, tangent, 0, 0)
    a = np.eye(n)-V@P@V
    D = 4*a@diag(m)@L@diag(m)@a.T
    f = (4*m**2*diag(L)-diag(D))/diag(V)
    e = -2*diag(P@diag(m)@W)
    T0 = diag(diag(L))-k@W@k-B*D+diag(f)
    h0 = diag(L)*m - T0@m + e
    check = np.r_[-B.ravel(), T0.ravel(), h0, off(T0).ravel(), -np.sum((k+E)*W)/2]
    np.testing.assert_allclose(r0[:-1], check, atol=3e-8, rtol=1e-7)
    Y = lam-k@W@k-B*D
    d = solve(np.eye(n)+G@V@V-2*G@diag(m)@C@diag(m),
              (np.eye(n)+G@V@V)@f + diag(Z@Y@Z.T) - 2*G@diag(m)@C@e)
    dm = C@(m*d-e)
    extra = Z@(-Y+diag(d-f))@Z.T - 2*B@diag(m*dm)@B
    assert norm(diag(extra)) < 1e-12
    dv = diag(-2*m*dm)
    dR = dv + dv@B@V + V@B@dv + V@extra@V + np.outer(m, dm) + np.outer(dm, m)
    r1 = change(m, R, tangent, dm, dR)
    hp, jp = original[2:4]
    residual = spins(hp, jp)[1] - m
    pred = (np.sum(lam*(C-u))-residual@lam@residual)/2
    assert abs(pred-r1[-1]) < 3e-8
    assert abs(np.sum(lam*(C-u))-np.sum(W*(E+E@C@E))) < 1e-12
    np.testing.assert_allclose(r1[:-2], np.r_[(extra-B).ravel(),
                               (diag(diag(L)+d)-lam).ravel(), lam@m,
                               -off(lam).ravel()], atol=3e-8, rtol=1e-7)


@pytest.mark.parametrize("seed", range(6))
def test_entropy_and_pressure_small(seed):
    m, B, V, C, R = sample(seed, n=5)
    _, _, h, J, H0, F = moments(m, R)
    n = len(m)
    x = np.array(list(product((-1, 1), repeat=n)))
    i, j = np.triu_indices(n, 1)
    T = np.column_stack([x, x[:, i]*x[:, j]])
    raw = np.r_[m, R[i, j]]
    a = np.r_[h, J[i, j]]
    for _ in range(6):
        z = T@a
        p = np.exp(z-logsumexp(z))
        center = p@T
        cov = (T.T*p)@T - np.outer(center, center)
        a += solve(cov, raw-center)
    assert norm(p@T-raw) < 1e-12
    H = -p@np.log(p)
    S = np.sum(abs(B)**3)
    assert abs(H-H0) < S
    assert abs(spins(h, J)[0]-F) < S


@pytest.mark.parametrize("seed", [91, 54, 28])
def test_approach_deterministic_spin(seed):
    m, B, V, C, R = sample(seed, n=5)
    values = []
    for x in [0.99, 0.9999, 0.999999, None]:
        if x is None:
            m = m[1:]
            B = B[1:, 1:]
        else:
            m[0] = x
        v = 1-m*m
        r = diag(v) + B*np.outer(v, v) + np.outer(m, m)
        _, _, h, J, _, F = moments(m, r)
        values.append(spins(h, J)[0] - F)
    assert abs(values[-1]-values[-2]) < 1e-9
