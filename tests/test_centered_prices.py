"""Independent checks on the fixed table and the centered prices calculation."""

from decimal import Decimal, localcontext
import json
import math

import numpy as np
import pytest
from scipy.special import ndtr

from scripts import centered_prices as cert


def saved():
    return json.loads(cert.TABLE.with_name("result.json").read_text())


@pytest.mark.parametrize("edge", [0, 70, 2497, 3255])
def test_bin_integrals_by_normalized_recurrence(edge):
    # Single cut gives (-infty,edge], (edge,infty).
    with localcontext() as ctx:
        ctx.prec = 80
        t = Decimal(edge) / 1000
        inv = Decimal("0.398942280401432677939946059934381868475858631164934657665925829")
        old, val = Decimal(0), inv * (-(t*t)/2).exp()
        for d, (l, u) in enumerate(cert.hermite([edge]), 1):
            root = Decimal(d).sqrt()
            assert abs(Decimal(u)/cert.S - val/root) < Decimal("1e-17")
            assert l + u in (-1, 0)  # rounded-down interval midpoints
            old, val = val, (t*val - Decimal(d-1).sqrt()*old)/root


def test_law_against_direct_conditioning():
    ref = saved()["lower"]
    edges = np.asarray(ref["edges"]) / 1000
    p = np.diff(np.r_[0, ndtr(edges), 1])
    h = -np.diff(np.r_[0, np.exp(-edges**2/2)/math.sqrt(2*math.pi), 0])
    m = np.loadtxt(cert.TABLE, skiprows=1)
    assert np.all(m == -m[::-1, ::-1])
    assert np.all(abs(m) <= 1)
    for label, score in [("q1_lower", h@m@p), ("q2_lower", p@m@h)]:
        assert 0 < score - float(ref[label]) < 1e-9
    # Directly integrate the centered prediction over the uniform seed.
    knots = np.unique(np.r_[-1, m.ravel(), 1])
    cost = 0
    means = m @ p
    for l, r in zip(knots, knots[1:]):
        expected = np.where(m >= r, 1, -1) @ p
        cost += p @ ((expected-means)**2) * ((r-l)/2)
    assert 0 < cost - float(ref["second_constant"]) < 1e-9
    assert float(ref["first_sum"]) < cost < float(ref["second_sum"])
    assert float(ref["second_sum"]) < 1 - p @ (m*m) @ p


@pytest.mark.parametrize("seed", [37, 42, 705, 781])
def test_hull_against_exhaustive_active_sets(monkeypatch, seed):
    # Enumerate all candidate sets of binding prefixes on a tiny instance.
    rng = np.random.default_rng(seed)
    n = 5
    monkeypatch.setattr(cert, "M", n)
    monkeypatch.setattr(cert, "D", 3)
    q = rng.integers(1, 10, size=2)
    p = rng.integers(1, 9, size=(2, 4))
    p[1, 0] += p[0].sum()
    coeff = [[int(c)*cert.S for c in row] for row in p]
    answer = cert.lower_hull(*(int(c)*cert.S for c in q), *coeff)[0]/cert.S
    budget = np.r_[0, *(np.polynomial.polynomial.polyval(np.arange(n)/n, row) for row in p)]
    x = np.r_[0, np.cumsum(np.repeat(q*q/n, n))]
    optimum = 0
    for mask in range(1 << (2*n-1)):
        a = [0] + [j+1 for j in range(2*n-1) if mask >> j & 1] + [2*n]
        if np.all(np.interp(x, x[a], budget[a]) <= budget + 1e-12):
            optimum = max(optimum, np.sum(np.sqrt(np.diff(x[a])*np.diff(budget[a]))))
    assert abs(answer - optimum) < 1e-10


@pytest.mark.parametrize("v", [0.0, 0.03, 0.4, 0.6, 1.0, 5.2])
def test_upper_cost_by_maximization(v):
    t = int(Decimal(str(v))*cert.S)
    z = min(1, v/0.6)
    assert abs(cert.chi_upper(t)/cert.S - (v*z - 0.30*z*z)) < 1e-14


def test_upper_by_independent_gaussian_quadrature():
    # A separate continuous-price estimate at the same two prices.
    # Its proximity is just a scale check.
    z = np.linspace(-8, 8, 801)
    p = np.exp(-z*z/2)
    p /= p.sum()
    y = math.sqrt(.21)*z - .58*(2*ndtr(z)-1)
    x = math.sqrt(.79)*z
    h = np.zeros_like(x)
    for _ in range(24):
        v = x[:, None] + y - .58*h[:, None]
        h = (h + np.clip(v/.60, -1, 1)@p)/2
    v = x[:, None] + y - .58*h[:, None]
    opt = np.clip(v/.60, -1, 1)
    d = .59 + .29*p@(h*h) + p@(opt*(v-.30*opt))@p
    val = 2*d/3 * math.sqrt(d/(3*(.79*.29+.30)))
    assert 0 < float(saved()["upper"]["g_upper"]) - val < .00002
