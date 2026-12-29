"""Scouting the centered Boolean optimum. Floating point, not a certificate."""

from argparse import ArgumentParser
import math

import numpy as np
from scipy.optimize import minimize
from scipy.special import erf, roots_legendre


def grid(n):
    x, w = roots_legendre(n)
    x = x * 9.0
    w = w * 9.0 / math.sqrt(2 * math.pi) * np.exp(-x * x / 2)
    return x, w / w.sum()


def price(pars, n=192, report=False):
    r, l, b = pars
    z, p = grid(n)
    rank = erf(z / math.sqrt(2))
    v = z[:, None] * math.sqrt(r) + z * math.sqrt(1 - r) - 2 * l * rank
    h = np.clip(z * math.sqrt(r) / (2 * (b + l)), -1, 1)
    for _ in range(40):
        m = np.clip((v - (2 * l * h)[:, None]) / (2 * b), -1, 1)
        h1 = m @ p
        if abs(h1 - h).max() < 1e-13:
            break
        h = (h1 + h) / 2
    assert abs(h1 - h).max() < 1e-11
    score = p @ (m * (v + 2 * l * rank)) @ p
    t1 = 1 - p @ (m * m) @ p
    tr = 1 - p @ (h * h) - 2 * p @ m @ (p * rank)
    a = l * r + b
    d = score + l * tr + b * t1
    c = math.sqrt(d / (3 * a))
    gap = math.sqrt(1 - r) - 2 * l * math.sqrt(2 / math.pi)
    bound = (2 / 3) * d * c
    if report:
        print(dict(r=float(r), l=float(l), b=float(b), q=float(score),
                   c=float(c), tr=float(tr), t1=float(t1), a=float(a), d=float(d),
                   margin=float(gap), bound=float(bound), residual=float(tr - r * t1)))
    return bound


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--n", type=int, default=192)
    options = parser.parse_args()
    par = [0.81, 0.24, 0.35]
    fit = minimize(price, par, args=(options.n,), method="Nelder-Mead",
                   bounds=[(0.50, 0.9999), (0.001, 0.48), (0.22, 0.9)],
                   options=dict(xatol=1e-8, fatol=1e-10))
    print(fit.message, fit.nfev)
    for n in (options.n, 2 * options.n, 4 * options.n):
        price(fit.x, n, True)
