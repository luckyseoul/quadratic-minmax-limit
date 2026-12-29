"""Finite checks for STOPPED_SPINS and RANDOM_PRESSURE. No asymptotic tests."""

from itertools import product

import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
import pytest


def logsumexp(x):
    return np.logaddexp.reduce(x)


@pytest.mark.parametrize("b", [.07, .51, .87, 1.])
def test_survival_energy_entropy(b):
    # For q=0 the marginal density is a normal times normalized cosh.
    # Integrate the actual independent stopping density, including both costs.
    z, w = hermgauss(170)
    z, w = z*np.sqrt(2), w/np.sqrt(np.pi)
    x, h = leggauss(80)
    t, h = (x+1)/2, h/2
    y = b*np.sqrt(t[:, None])*z
    weights = w*np.cosh(y)*np.exp(-.5*b*b*t[:, None])
    assert np.max(abs(weights.sum(1)-1)) < 1e-14
    m, v = np.tanh(y), np.cosh(y)**(-2)
    r = (weights*v).sum(1)
    rprime = -b*b*(weights*v**2).sum(1)
    assert np.min((weights*v**3).sum(1)+.75*rprime/b**2) > 0
    survival = (1-t)/r
    density = (r+(1-t)*rprime)/r**2
    assert np.all(np.diff(survival) < 0)
    assert np.min(density) >= 0
    assert abs(h@density-1) < 1e-11
    # Integrate E[m_s B_s] up to each t before integrating against the density.
    s = t[:, None]*t
    rs = np.exp(-.5*b*b*s)*(1/np.cosh(b*np.sqrt(s[:, :, None])*z)@w)
    energy = (h*density*t)@(b*rs@h)
    entropy = (h*density)@((weights*(np.log(2*np.cosh(y))-y*m)).sum(1))
    assert abs(energy-b/2) < 1e-11
    assert abs(entropy-np.log(2)+b*b/4) < 1e-11
    assert abs(b*energy+entropy-np.log(2)-b*b/4) < 1e-11


def signs(n):
    return np.array(list(product([-1., 1.], repeat=n)))


def entropy(p):
    return -p@np.log(p)


@pytest.mark.parametrize("gain", [.2, .7, 1.7])
def test_revealed_batches(gain):
    # Enumerate all seed and spin laws. Early seeds affect later batches
    # through the first history, including information beyond their spins.
    seeds = x = signs(5)
    u = seeds.T
    f = np.tanh(gain*np.array([
        .2-u[0], -.15-u[1],
        .7*u[0]-.3*u[1]-u[2], .5*u[1]-u[3],
        .5*u[2]+.6*u[3]-.3*u[0]-u[4]
    ])).T
    p = ((1+x[None, :, :]*f[:, None, :])/2).prod(2)
    assert np.max(abs(p.sum(1)-1)) < 1e-14
    bound = 0.
    for left, right in [(0, 2), (2, 4), (4, 5)]:
        for past in signs(left):
            rows = (seeds[:, :left] == past).all(1)
            means = f[rows, left:right].mean(0)
            prob = ((1+signs(right-left)*means)/2).prod(1)
            actual = np.array([
                p[rows][:, (x[:, left:right] == play).all(1)].sum(1).mean()
                for play in signs(right-left)
            ])
            assert np.max(abs(actual-prob)) < 1e-14
            bound += entropy(prob)/2**left
    assert entropy(p.mean(0)) > bound > np.mean([entropy(q) for q in p])


def profile(n, u):
    z = np.repeat([1., -1.], n//2)
    w2 = (1+(1-u)*np.outer(z, z)-(2-u)*np.eye(n))/n
    return np.sqrt(np.maximum(w2, 0.))


@pytest.mark.parametrize("u", [0., .04, .7, 1.])
def test_balanced_increment_variance(u):
    n = 6
    w = profile(n, u)
    p = signs(n)
    i, j = np.triu_indices(n, 1)
    direct = (((p[:, i]*p[:, j]-1)*w[i, j])**2).sum(1)
    comparison = n-p.sum(1)**2/n
    assert np.linalg.eigvalsh(w*w-1/n).min() >= -(2-u)/n-1e-12
    assert np.max(abs(direct-((w*w).sum()-((p@(w*w))*p).sum(1)))) < 1e-13
    assert np.max(direct-comparison) < 1e-12


@pytest.mark.parametrize("u", [0., .1, .5, 1.])
def test_weighted_message_histories(u):
    # Linear f_l=Z_l. All expectations over initial Gaussian seeds reduce
    # to inner products of rows. Enumerate the signing including zero edges.
    n = 4
    w = profile(n, u)
    i, j = np.triu_indices(n, 1)
    a, b, c = .3, .6, -.2
    z0 = np.eye(n)
    mean = np.zeros((n, n))
    energy = 0
    for s in signs(len(i)):
        edges = np.zeros((n, n))
        edges[i, j] = edges[j, i] = w[i, j]*s
        z1 = edges
        z2 = edges@edges-np.diag((edges**2).sum(1))
        f = a*z0+b*z1+c*z2
        C = f@f.T
        mean += C/2**len(i)
        energy += (edges*C).sum()/2/2**len(i)
    assert np.max(abs(mean-np.diag(np.diag(mean)))) < 1e-13
    # Each endpoint contributes, with no immediate reversal at round 2.
    exact = a*b*(w*w).sum()+b*c*(((w*w).sum(1)**2).sum()-(w**4).sum())
    assert abs(energy-exact) < 1e-13


@pytest.mark.parametrize("p", [.003, 1., 5., 40.])
def test_negative_power_and_change_of_measure(p):
    n = 5
    i, j = np.triu_indices(n, 1)
    spins = signs(n)
    g = signs(len(i))
    energy = g@(spins[:, i]*spins[:, j]).T/np.sqrt(n)
    for value in (np.abs(energy).max(1),
                  np.log(np.cosh(.8*energy).mean(1))):
        z = logsumexp(-p*value)
        prob = np.exp(-p*value-z)
        F = (np.log(len(value))-z)/p
        assert abs(F-prob@value-(np.log(len(value))-entropy(prob))/p) < 2e-10
        assert -1e-11 <= F-value.min() <= np.log(len(value))/p
        assert F <= value.mean()+1e-11
