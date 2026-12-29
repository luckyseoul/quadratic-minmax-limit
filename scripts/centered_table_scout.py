"""Differentiate the budget hull of a two-interval rule. Scouting only."""

from argparse import ArgumentParser

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize
from scipy.special import ndtr, ndtri, roots_legendre

import centered_two_interval_scout as herm


def grid(n, count, degree):
    edges = ndtri(np.arange(1, n) / n) * 1.55
    p = np.diff(np.r_[0, ndtr(edges), 1])
    p = (p + p[::-1]) / 2
    x = -np.diff(np.r_[0, np.exp(-edges**2 / 2) / np.sqrt(2 * np.pi), 0]) / p
    # Plackett formula for bivariate bin probabilities, d r / sqrt(1-r^2)
    # integrated in angle from zero correlation to the requested correlation.
    r = 1 - np.linspace(1, 0, count + 1)**2
    z, w = roots_legendre(degree)
    a = -(edges[:, None] - edges)**2 / 4
    b = -(edges[:, None] + edges)**2 / 4
    pp = p[:, None] * p
    out = [pp]
    mass = np.zeros_like(a)
    for t, s in zip(r[:-2], r[1:-1]):
        left = np.arcsin(t)
        h = (np.arcsin(s) - left) / 2
        for k, weight in zip(np.sin(left + (1 + z) * h), w):
            mass += weight * h / (2 * np.pi) * np.exp(a / (1 - k) + b / (1 + k))
        out.append(pp + np.diff(np.diff(np.pad(mass, 1), axis=0), axis=1))
    out.append(np.diag(p))
    rr = np.column_stack([np.r_[r, np.ones(count)], np.r_[np.zeros(count), r]])
    return x, p, np.array(out).reshape(len(r), -1), rr


def hull(q, z, rr):
    x = rr @ (q * q)
    active = []
    for i in range(len(x)):
        while len(active) > 1:
            j, k = active[-2:]
            if (z[k] - z[j]) * (x[i] - x[k]) < (z[i] - z[k]) * (x[k] - x[j]):
                break
            active.pop()
        active.append(i)
    dx, dz = np.diff(x[active]), np.diff(z[active])
    slope = np.sqrt(dz / dx)
    g = dx @ slope
    adj = np.zeros_like(z)
    adj[active] = -np.diff(np.r_[0, 0.5 / slope, 0])
    return g, (slope @ np.diff(rr[active], axis=0)) * q, adj


class Table:
    def __init__(self, n, count, degree):
        self.x, self.p, self.w, self.rr = grid(n, count, degree)
        self.n = n
        self.scale = np.sqrt(self.w[0].reshape(n, n)) * n
        self.scale = np.maximum(self.scale, 0.08)

    def unpack(self, v):
        m = v.reshape(self.scale.shape) / self.scale
        return (m - m[::-1, ::-1]) / 2

    def fun(self, v):
        # Accumulate the derivative of the absolute difference by sorted ranks.
        m = self.unpack(v)
        p, x, w, n = self.p, self.x, self.w, self.n
        h = m @ p
        q = np.array([(p * x) @ h, (p @ m) @ (x * p)])
        total = n * n
        row, col = np.divmod(np.argsort(m, axis=None), n)
        ranked = np.zeros((total, n))
        ranked[np.arange(total), row] = p[col]
        centers = 2 * ranked.cumsum(axis=0) - ranked - 1
        ranks = np.empty_like(centers)
        ranks[n * row + col] = centers
        ranks = ranks.reshape(n, n, n)
        product = ((m * p)[:, :, None] * ranks).sum(axis=1)
        a = h[:, None] * h + product + product.T
        mat = m.T @ (p[:, None] * m)
        diff = m[:, :, None] - m[:, None, :]
        b = mat + np.einsum('i,ijk->jk', p, np.abs(diff))
        t = np.r_[1 - w @ a.ravel(), 1 - w[1:] @ b.ravel()]
        t[0] = 0
        g, dq, dt = hull(q, t, self.rr)
        da = (dt[1:len(w)] @ w[1:]).reshape(n, n)
        db = (dt[len(w):] @ w[1:]).reshape(n, n)
        grad = p[:, None] * p * (dq[0] * x[:, None] + dq[1] * x)
        grad -= 2 * p * ((da @ h)[:, None] + np.einsum('ik,ijk->ij', da, ranks))
        grad -= 2 * p[:, None] * (m @ db + np.einsum('jk,ijk->ij', db, np.sign(diff)))
        self.result = (float(g), *map(float, q), float(t[len(w)-1]), float(t[-1]),
                       int(np.count_nonzero(dt)), float(np.min(np.diff(m, axis=1))))
        grad = (grad - grad[::-1, ::-1]) / 2
        return -g, -(grad / self.scale).ravel()

    def fit(self, share, iterations):
        x = self.x
        z = x[:, None] * np.sqrt(share) + x * np.sqrt(1 - share)
        m = np.sign(z) * np.interp(abs(z), [0, 0.727, 1.012, 1.168, 1.238],
                                  [0, 0.543, 0.765, 0.905, 1])
        start = (m * self.scale).ravel()
        direction = np.random.default_rng(987).standard_normal(start.shape)
        v = start * 0.99 + direction * 0.00001
        probe = np.random.default_rng(345).standard_normal(start.shape)
        eps = 1e-8
        delta = (self.fun(v + eps * probe)[0] - self.fun(v - eps * probe)[0]) / (2 * eps)
        predicted = self.fun(v)[1] @ probe
        print("gradient check", float(delta), float(predicted))
        assert abs(delta - predicted) < 1e-5
        self.fun(start)
        print("before", self.result)
        s = self.scale.ravel()
        fit = minimize(self.fun, start, method="L-BFGS-B", jac=True, bounds=list(zip(-s, s)),
                       options=dict(ftol=1e-14, gtol=1e-10, maxiter=iterations, maxcor=20))
        self.fun(fit.x)
        print(fit.message, fit.nfev, "after", self.result)
        return self.unpack(fit.x)


def interpolate(x, m, z):
    def sym_monotone(v):
        w = np.maximum.accumulate(v, axis=1)
        return (w - w[::-1, ::-1]) / 2
    z = np.clip(z, x.min(), x.max())
    f = PchipInterpolator(x, m, axis=0)(z)
    v = PchipInterpolator(x, sym_monotone(f), axis=1)(z)
    return sym_monotone(v)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--n", type=int, default=56)
    parser.add_argument("--iterations", type=int, default=300)
    parser.add_argument("--degree", type=int, default=12)
    parser.add_argument("--count", type=int, default=64)
    parser.add_argument("--share", type=float, default=0.87)
    parser.add_argument("--eval", type=int, default=768)
    parser.add_argument("--depth", type=int, default=2048)
    parser.add_argument("--levels", type=int, default=8192)
    opts = parser.parse_args()
    print(opts)
    table = Table(opts.n, opts.count, opts.degree)
    m = table.fit(opts.share, opts.iterations)
    x = table.x
    np.savetxt("table.txt", np.vstack([x, m]), fmt="%.12f")
    y, p, u = herm.grid(opts.eval, opts.depth)
    q1, q2, a, b, t = herm.calc(interpolate(x, m, y), p, u, opts.depth, opts.levels)
    r = 1 - np.linspace(1, 0, 4097) ** 2
    mat = r[:, None] ** np.arange(opts.depth + 1)
    print("interpolated", *map(float, [q1, q2, a.sum(), b.sum(), t,
                                        herm.score(q1, q2, a, b, t, r, mat),
                                        herm.score(q1, q2, a, b, t, r, mat, True)]))
