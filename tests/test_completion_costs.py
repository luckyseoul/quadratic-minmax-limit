"""Check the identities at common temperatures, keeping all signing laws distinct."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, cosh, exp, fsum, log, tanh

import pytest


def signs(n):
    return product((-1, 1), repeat=n)


@lru_cache(None)
def edges(n):
    return tuple(combinations(range(n), 2))


@lru_cache(None)
def chars(n):
    return tuple(tuple(x[i]*x[j] for i, j in edges(n)) for x in signs(n))


@lru_cache(None)
def powers(score):
    return (F(2)**score+F(2)**(-score))/2


def dot(a, b):
    return sum(z*w for z, w in zip(a, b, strict=True))


@lru_cache(None)
def hist(n, a):
    return Counter(abs(dot(a, row)) for row in chars(n))


@lru_cache(None)
def partition(n, a):
    # T = 1/log(2), orientations averaged together.
    return sum(count*powers(y) for y, count in hist(n, a).items())/2**n


def avg(items):
    data = list(items)
    return sum(data, F(0))/len(data)


@lru_cache(None)
def raw(n, r):
    # S = T/r. The dictionary entries are unnormalized relative densities.
    w = {a: partition(n, a)**(-r) for a in signs(comb(n, 2))}
    return w, avg(w.values())


def blocks(k, t):
    return tuple(signs(k*t+comb(t, 2)))


def join(k, t, base, a, b=None, j=None):
    """Index new edges by block and identify both copies of the base."""
    n = k+t+(t if b is not None else 0)
    parts = [base, a, b, j]
    queues = [iter(group) if group is not None else None for group in parts]
    result = []
    for lo, hi in edges(n):
        idx = 0 if hi < k else 1 if hi < k+t else 3 if k <= lo < k+t else 2
        result.append(next(queues[idx]))
    for seq in queues:
        if seq is not None:
            assert next(seq, None) is None
    return tuple(result)


@lru_cache(None)
def extensions(k, t, base, r):
    z = partition(k, base)
    h = {a: (partition(k+t, join(k, t, base, a))/z)**(-r) for a in blocks(k, t)}
    total = sum(h.values())
    return avg(h.values()), {a: val/total for a, val in h.items()}


def kl(p, q):
    return fsum(float(v)*log(v/q[x]) for x, v in p.items())


@pytest.mark.parametrize("k,t", [(2, 1), (3, 1), (4, 1), (2, 2)])
@pytest.mark.parametrize("r", [1, 3])
def test_common_base_exact(k, t, r):
    # One enumeration on the large graph, a separate assembly from two smaller ones.
    n = k+t
    wk, zk = raw(k, r)
    wn, zn = raw(n, r)
    wbig, zbig = raw(n+t, r)
    pk = {x: w/(zk*len(wk)) for x, w in wk.items()}
    pn = {x: w/(zn*len(wn)) for x, w in wn.items()}
    rm, rp = {}, {}
    left, right, weighted, square_root = [], [], F(0), F(0)
    for base in wk:
        cost, pi = extensions(k, t, base, r)
        rm[base] = sum(pn[join(k, t, base, a)] for a in pi)
        ratio = cost*zk/zn
        assert rm[base] == pk[base]*ratio
        assert cost <= 1
        left.append(-float(rm[base])*log(cost))
        for a, pa in pi.items():
            full = join(k, t, base, a)
            assert pn[full] == rm[base]*pa
            bigcost, _ = extensions(n, t, full, r)
            rp[full] = pn[full]*bigcost*zn/zbig
            right.append(-float(pn[full])*log(bigcost))
            conditional = F(0)
            for b, pb in pi.items():
                other = join(k, t, base, b)
                for j in signs(t*t):
                    large = join(k, t, base, a, b, j)
                    factor = wbig[large]*wk[base]/(wn[full]*wn[other])
                    conditional += pb*factor/2**(t*t)
            assert conditional == bigcost/cost
            weighted += pn[full]*ratio*conditional
            square_root += pn[full]/ratio
    assert sum(rm.values()) == sum(rp.values()) == square_root == 1
    assert fsum(left) == pytest.approx(-log(zn/zk)-kl(rm, pk), abs=1e-12)
    assert fsum(right) == pytest.approx(-log(zbig/zn)+kl(pn, rp), abs=1e-12)
    assert weighted == zbig*zk/zn**2
    if k == 4:
        assert rm != pk


@pytest.mark.parametrize("base", [(1,), (1, 1, -1), (1, -1, 1, -1, 1, 1)])
def test_joining_sign_exact(base):
    k = next(i for i in range(2, 5) if comb(i, 2) == len(base))
    weights = {(s, x): F(2)**(s*dot(base, ch))/(2**(k+1)*partition(k, base))
               for x, ch in zip(signs(k), chars(k), strict=True) for s in (-1, 1)}
    assert sum(weights.values()) == 1
    costs = {a: partition(k+1, join(k, 1, base, a))/partition(k, base)
             for a in signs(k)}
    for a, b in product(costs, repeat=2):
        z = h = F(0)
        for (s, x), prob in weights.items():
            u, v = dot(a, x), dot(b, x)
            mass = prob/(costs[a]*costs[b])
            z += mass*powers(u)*powers(v)
            h += mass*s*(F(2)**u-F(2)**(-u))*(F(2)**v-F(2)**(-v))/4
        joint = {}
        for j in (-1, 1):
            large = join(k, 1, base, a, b, (j,))
            joint[j] = partition(k+2, large)/(partition(k, base)*costs[a]*costs[b])
            assert joint[j] == F(5, 4)*z+j*F(3, 4)*h
        assert min(joint.values()) == F(5, 4)*z-F(3, 4)*abs(h)


def thermo(n, temp, scale):
    scores, entropies = {}, {}
    for a in signs(comb(n, 2)):
        mass = {y: count*cosh(y/temp) for y, count in hist(n, a).items()}
        z = fsum(mass.values())
        scores[a] = temp*log(z/2**n)
        energy = fsum(v*y*tanh(y/temp) for y, v in mass.items())/z
        entropies[a] = (energy-scores[a])/temp
    weights = {a: exp(-v/scale) for a, v in scores.items()}
    z = fsum(weights.values())
    value = -scale*log(z/len(weights))
    dx = fsum(v*entropies[a] for a, v in weights.items())/z
    de = fsum(v*log(v*len(weights)/z) for v in weights.values())/z
    return value, dx, de


@pytest.mark.parametrize("temp,scale", [(0.5, 0.25), (1.2, 0.7), (2.3, 1.8)])
def test_derivatives_and_penalties(temp, scale):
    n = 5
    value, dx, de = thermo(n, temp, scale)
    step = 1e-5
    dt = (thermo(n, temp+step, scale)[0]-thermo(n, temp-step, scale)[0])/(2*step)
    ds = (thermo(n, temp, scale+step)[0]-thermo(n, temp, scale-step)[0])/(2*step)
    assert dt == pytest.approx(-dx, abs=1e-8)
    assert ds == pytest.approx(de, abs=1e-8)
    # Choose independent penalty coefficients so both first derivatives vanish here.
    a, b = dx/temp**2, de*scale**4
    energy = value-scale*de+temp*dx
    assert value+a*temp**3/3+b/(3*scale**3) == pytest.approx(
        energy-2*temp*dx/3+4*scale*de/3)
