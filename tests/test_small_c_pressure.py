"""Finite consistency checks for the two derivations of the small-c pressure.

The arguments taking n to infinity are separate. Larger parameter examples
here check algebra of the continued formula only.
"""
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import factorial, log, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import softmax

TABLE = Path(__file__).resolve().parents[1]/"evidence"/"pressure_series_20261216"/"coefficients.json"
LIMITS = json.loads(TABLE.read_text())["limits"]


def times(a, b, n):
    return [sum(a[i]*b[k-i] for i in range(k+1)
                if i < len(a) and k-i < len(b)) for k in range(n+1)]


def inverse(b, n):
    assert b[0] == 1
    a = [1]
    for k in range(1, n+1):
        a.append(-sum(a[k-i]*b[i] for i in range(1, min(k+1, len(b)))))
    return a


def counts(u, n):
    # Lagrange inversion at the root map variable.
    def mul(a, b):
        return times(a, b, n)

    def square(a):
        return mul(a, a)

    def inv(a):
        return inverse(a, n)

    # W(r,u) = r / H(r).
    h = mul(square(mul([1, 2], [1, 1])),
            inv(mul(square([1, 2, 0, -u]), [1, 1, -u])))
    # s' = (1-3ur²-2ur³)/(1+r)².
    f = mul([1, 0, -3*u, -2*u], inv([1, 2, 1]))
    terms = [0]
    for k in range(1, n+1):
        f = mul(f, h)
        assert f[k-1] % k == 0
        terms.append(f[k-1]//k)
    return terms


@pytest.mark.parametrize("u", range(-8, 9))
def test_against_spin_orbits(u):
    expected = [Q(0)]*11
    expected[1] = Q(1)
    for degree, ell, coeff in LIMITS:
        expected[degree//2] += Q(coeff)*(2*degree)*(-u)**ell
    assert counts(u, 10) == expected


def by_root_deletion(u, n):
    # Start from arbitrary bipartite maps. Mark half of the outer degree.
    m = [[1]]
    for k in range(1, n+1):
        a = [0]*(k+1)
        for p in range(k):
            for i, x in enumerate(m[p]):
                for j, y in enumerate(m[k-1-p]):
                    a[1+i+j] += x*y
        for i, x in enumerate(m[-1]):
            for j in range(1, i+1):
                a[j] += u*x
        m.append(a)
    # Remove root block decorations and parallel edges by triangular recursion.
    values = list(map(sum, m))
    w = [0]+times(times(values, values, n-1),
                   [1]+[u*x for x in values[1:]], n-1)
    residue = [0]+values[1:]
    power, result = [1], [0]
    for k in range(1, n+1):
        power = times(power, w, n)
        assert power[k] == 1
        result.append(residue[k])
        residue = [x-result[k]*y for x, y in zip(residue, power)]
    assert not any(residue)
    return result


@pytest.mark.parametrize("u", range(-7, 10))
def test_against_tutte_recursion(u):
    assert counts(u, 52) == by_root_deletion(u, 52)


def rotations(a):
    """All cyclic orders, fixing the least neighbor to be first."""
    from itertools import permutations

    return [(a[0], *seq) for seq in permutations(a[1:])]


def rooted_count(m, k):
    # Count labelled, cyclically ordered simple bipartite graphs.
    # Euler characteristic, connectivity and simple faces select the maps.
    v = m+2-k
    total = 0
    for a in range(2, v-1):
        b = v-a
        if a*b < m or m < 2*max(a, b):
            continue
        count = 0
        for edges in combinations(product(range(a), range(a, v)), m):
            neigh = [[] for _ in range(v)]
            for x, y in edges:
                neigh[x].append(y)
                neigh[y].append(x)
            if min(map(len, neigh)) < 2:
                continue
            reached = {0}
            for _ in range(v):
                reached |= {x for y in reached for x in neigh[y]}
            if len(reached) != v:
                continue
            for rot in product(*(rotations(row) for row in neigh)):
                next_dart = {(x, y): (y, row[i-1]) for y, row in enumerate(rot)
                             for i, x in enumerate(row)}
                faces = 0
                valid = True
                while next_dart and valid:
                    dart = next(iter(next_dart))
                    seen = set()
                    while dart in next_dart:
                        valid &= dart[0] not in seen
                        seen.add(dart[0])
                        dart = next_dart.pop(dart)
                    faces += 1
                count += valid and faces == k
        total += count*factorial(v)//(factorial(a)*factorial(b))
    # Two colorings, 2m darts, v! labelings.
    return Q(total*m, factorial(v))


@pytest.mark.parametrize("m,k", [(m, k) for m in range(4, 9)
                                  for k in range(2, m//2+1)])
def test_independent_embedded_map_count(m, k):
    expected = sum(Q(c)*4*m*(-1)**p for d, p, c in LIMITS
                   if (d, p) == (2*m, k-1))
    assert rooted_count(m, k) == expected


def signing(n, seed):
    a = np.random.default_rng(seed).choice([-1., 1.], (n, n))
    return np.triu(a, 1)+np.triu(a, 1).T


def states(n):
    return np.array(list(product((-1., 1.), repeat=n)))


def spin(l, w):
    x = states(len(l))
    p = softmax(((x@l)*x).sum(axis=1)*0.5+x@w)
    m = x.T@p
    return m, (x.T*p)@x-np.outer(m, m)


@pytest.mark.parametrize("n", range(3, 11))
def test_isotropic_covariance_and_removed_spin(n):
    j = signing(n, 14*n)
    j *= .12/np.linalg.norm(j, 2)
    # Exercise also the diagonal cancellation in the second deletion.
    y = j + np.diag(np.arange(n)/n)
    x = states(n)
    p = softmax(((x@y)*x).sum(axis=1)*.5)
    c = (x.T*p)@x
    assert np.linalg.norm(c-np.eye(n)-j, 2) < 60*.12**2
    d = 1+np.diag(y@c)
    residual = (np.diag(d)-y)@c-np.eye(n)
    for i in range(n):
        keep = np.arange(n) != i
        v = y[keep, i]
        m, cov = spin(y[keep][:, keep], v)
        assert np.allclose(residual[i, keep], m-cov@v, rtol=0, atol=4e-14)
        assert abs(residual[i, i]) < 4e-14
    # Exact binary tilt at every edge.
    for i, k in combinations(range(n), 2):
        products = x[:, i]*x[:, k]
        t = np.tanh(-2*j[i, k])
        newp = softmax(np.log(p)-2*j[i, k]*products)
        expected = t*((x.T*(p*products))@x-c*c[i, k])/(1+c[i, k]*t)
        assert np.max(abs((x.T*(newp-p))@x-expected)) < 5e-14


@pytest.mark.parametrize("p", range(2, 9))
def test_four_corner_general_law(p):
    x = states(p)
    rng = np.random.default_rng(300+p)
    # Includes nonlinear interactions and an arbitrary external linear field.
    logp = .06*rng.uniform(-1, 1, len(x))/p+x@rng.normal(size=p)
    mu = softmax(logp)
    flips = [np.arange(len(x)) ^ (1 << i) for i in range(p)]
    b = np.zeros((len(x), p, p))
    for i, j in combinations(range(p), 2):
        b[:, i, j] = b[:, j, i] = .5*(logp+logp[flips[i][flips[j]]]
                                        -logp[flips[i]]-logp[flips[j]])
    assert np.max(abs(np.linalg.eigvalsh(b))) <= .25
    # Conjugate -L by sqrt(mu). Off-diagonal terms equal -1.
    g = np.zeros((len(x), len(x)))
    for f in flips:
        g[np.arange(len(x)), f] = -1.
        g[np.diag_indices(len(x))] += np.sqrt(mu[f]/mu)
    lam = np.linalg.eigvalsh(g)
    assert abs(lam[0]) < 1e-10 and lam[1] >= 1.
    assert np.linalg.norm((x.T*mu)@x-np.outer(mu@x, mu@x), 2) <= 2


def action(j):
    vals = np.linalg.eigvalsh(j)
    d = brentq(lambda d: np.mean(1/(d-vals))-1, .5, 1.5, xtol=2e-15)
    return (len(j)*(d-1)-np.log(d-vals).sum())/2, np.linalg.inv(d*np.eye(len(j))-j)


@pytest.mark.parametrize("n", range(3, 15))
def test_spectral_laplacian(n):
    j = signing(n, 82*n)*.1/n
    val, r = action(j)
    r2 = r@r
    pred = .5*(n**2+np.trace(r2)-2*np.diag(r)@np.diag(r))
    pred -= (np.trace(r2@r2)-np.diag(r2)@np.diag(r2))/np.trace(r2)
    fd = 0
    eps = 1e-5
    for i, k in combinations(range(n), 2):
        change = np.zeros_like(j)
        change[i, k] = change[k, i] = eps
        a, gp = action(j+change)
        b, gm = action(j-change)
        assert abs((a-b)/(2*eps)-r[i, k]) < 1e-9
        fd += (gp[i, k]-gm[i, k])/(2*eps)
    assert abs(fd-pred) < 1e-8
    assert val >= 0


@pytest.mark.parametrize("n", range(4, 12))
def test_star_edit(n):
    j = .15*signing(n, n)
    i = 0
    chosen = range(1, n)
    delta = .2
    u = abs(j[i, 1])
    p = (1-np.tanh((1-delta)*u)/np.tanh(u))/2
    flips = states(n-1)
    freq = np.prod(np.where(flips < 0, p, 1-p), axis=1)
    x = states(n)
    fields = flips@(x[:, 1:]*j[i, 1:]).T*x[:, i]
    rest = np.sum(x[:, 1:]@j[1:, 1:]*x[:, 1:], axis=1)/2
    d = (n-1)*u*u
    v = np.expm1(2*delta*np.exp(4*sqrt(d))*d)
    for s in (1, -1):
        z = np.exp(s*(rest+fields)).mean(axis=1)
        r = np.exp(s*(rest+(1-delta)*fields[-1])).mean()
        expected = (np.cosh(u)/np.cosh((1-delta)*u))**len(chosen)
        assert abs(freq@z/r-expected) < 1e-12
        assert freq@z**2/(freq@z)**2 <= 1+v


def params(r, lam):
    red = r/(1+r)
    delta = lam*r*r/(1+r)
    d = 1+red+r*delta
    w = red*(1+delta)*(1+delta*red/(1-red**2))**2
    return red, delta, d, w


@pytest.mark.parametrize("r,lam", [(1/4, 4), (1/8, 2), (1/2, 3), (.4, 3),
                                    (1, .01), (2.5, .75), (1e-5, 1e4)])
def test_stieltjes_identity(r, lam):
    red, delta, d, w = params(r, lam)
    a = red-delta
    assert -1 < a < 1
    u = 1-lam*(d-1)
    t = w/(1+delta)
    k = 1024
    theta = pi*np.arange(1, k+1)/(k+1)
    x = 2*sqrt(t)*np.cos(theta)
    mass = 2*np.sin(theta)**2/(k+1)
    b = (1+red)*(1+a)-a*x**2/t
    rho = mass*b/((1+red)**2-red*x**2/t)
    nu = mass*b/((1+delta)*((1+a)**2-a*x**2/t))
    assert min(rho) > 0 and min(nu) > 0
    assert abs(rho.sum()-1) < 1e-12 and abs(nu.sum()-1) < 1e-12
    assert abs(rho@(x*x)-w) < 1e-12
    assert abs((rho/(d-x)).sum()-1) < 1e-11
    assert np.max(abs(nu*(u+lam*w*d/(d*d-x*x))-rho)) < 1e-12
    for z in (d, d+.5, 2j, 3+d):
        m = (rho/(z-x)).sum()
        assert abs((z-w*(nu/(z-x)).sum())*m-1) < 2e-11


@pytest.mark.parametrize("lam", [.1, .5, 1., 4., 12., 100.])
@pytest.mark.parametrize("factor", [1.0, 1.5, 5.])
def test_continuation_with_atom(lam, factor):
    rs = (1+sqrt(1+lam))/lam
    w = factor*rs*(2+3*rs)
    d = (1+1/lam+sqrt((1+1/lam)**2+4*w))/2
    k = d/lam
    b = w+k
    a1, a2 = (sqrt(d+k)-sqrt(k))**2, (sqrt(d+k)+sqrt(k))**2
    # Factor the discriminant (d²-a1)(d²-a2).  At the endpoint
    # floating subtraction before sqrt creates a spurious O(sqrt(eps)) term.
    gap = d*(factor-1)*rs*(2+3*rs)/(d+2*rs-1/lam)
    discriminant = (d*d-a1)*gap
    assert abs(discriminant-(b*b-4*k*d*d)) < 2e-13*b*b
    atom = (b+sqrt(discriminant))/(2*w)
    assert abs(d*(1+2*rs)-a2) < 1e-12*max(1, a2)
    assert a2 <= d*d*(1+1e-13)
    assert a1 > 0 and 0 < atom < 1

    def integrate(f):
        def val(t):
            y = d+2*k+2*sqrt(k*(d+k))*np.cos(t)
            x2 = gap+4*sqrt(k*(d+k))*np.sin(t/2)**2
            return (2/pi)*np.sin(t)**2*(d+k)/y*f(y, x2)
        return quad(val, 0, pi, epsabs=1e-11, epsrel=1e-11)[0]

    assert abs(integrate(lambda y, v: 1)-1) < 1e-10
    assert abs(integrate(lambda y, v: log(y))-log(d)+1-(1+lam)*log(1+1/lam)) < 1e-10
    assert abs(integrate(lambda y, v: d/y)-1) < 1e-10
    assert abs(integrate(lambda y, v: k*y/(w*v))+atom-1) < 5e-10
    for z in (d+1, 2*d+2):
        m = integrate(lambda y, v: z/(z*z-v))
        h = integrate(lambda y, v: z/(z*z-v)*k*y/(w*v))+atom/z
        assert abs((z-w*h)*m-1) < 1e-9


@pytest.mark.parametrize("r,lam", [(.125, 1), (.25, 4), (.75, 1), (1., 1.5),
                                    (.7, 10), (2., .625), (10., .4), (3., 1.)])
def test_pressure_derivative_and_rate(r, lam):
    red, delta, d, w = params(r, lam)
    # Evaluate the integral by implicit inversion at the quadrature nodes.
    def value(k):
        def f(t):
            x = brentq(lambda v: params(v, k)[3]-t, 0., 2*r+1, xtol=1e-15)
            return x*(1+k*x*x)/(1+x)/(4*t)
        return quad(f, 0, w, epsabs=1e-12, epsrel=1e-12)[0]

    eps = 2e-5*lam
    i = (np.log1p(delta)-delta+.5*delta**2
         -lam**2/2*(np.log1p(-red*red)+red*red))/4
    assert i > 0 and d > 1
    assert abs(i+lam**2*(value(lam+eps)-value(lam-eps))/(2*eps)) < 5e-9


def test_symbolic_count_derivative():
    import sympy as sy
    r, lam = sy.symbols("r lam", positive=True)
    red, delta, d, w = params(r, lam)
    # s(r) = d-1 and W(r) = w.
    jac = sy.diff(d, lam)*sy.diff(sy.log(w), r)-sy.diff(d, r)*sy.diff(sy.log(w), lam)
    rate4 = (sy.log(1+delta)-delta+delta**2/2
             -lam**2/2*(sy.log(1-red**2)+red**2))
    assert sy.factor(sy.diff(rate4, r)+lam**2*jac) == 0
    u = 1-lam*(d-1)
    z = sy.Symbol("z")
    disc = z*(u*(d*d-z)+lam*w)**2-4*w*(d*d-z)*(u*(d*d-z)+lam*w*d)
    y = d*d+(1+2*r)*lam*w/u
    t = w/(1+delta)
    assert sy.factor(disc-u**2*(z-y)**2*(z-4*t)) == 0
