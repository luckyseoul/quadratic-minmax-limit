"""Scout for a two-normal centered rule. No certified bounds."""

import math
from argparse import ArgumentParser

import numpy as np
from scipy.special import ndtr, erf


def grid(n, d):
    y = np.linspace(-8, 8, n - 1)
    # Take differences on the lower half, then reflect to avoid
    # cancellation of probabilities in the positive Gaussian tail.
    assert n % 2 == 0
    p = np.diff(np.r_[0, ndtr(y[:n // 2])])
    p = np.r_[p, p[::-1]]
    z = np.exp(-y * y / 2) / math.sqrt(2 * math.pi)
    u = [p]
    f, g = 0.0, z
    for h in range(1, d + 1):
        u.append(np.diff(np.r_[0, -g, 0]) / math.sqrt(h))
        f, g = g, (y * g - math.sqrt(h - 1) * f) / math.sqrt(h)
    x = u[1] / p
    return x, p, np.array(u)


def calc(m, p, u, d, levels):
    # Quantized m for cheap first-interval projections.
    k = np.int32(np.rint((1 + m) * (levels / 2)))
    k = np.clip(k, 0, levels)
    means = np.linspace(-1, 1, levels + 1)
    hist = np.vstack([np.bincount(row, weights=p, minlength=levels + 1) for row in k])
    # Expectation of sign(m-U) at uniform U in each level interval.
    r = 1 - 2 * np.cumsum(hist, axis=1)[:, :-1]
    r -= r.mean(axis=1, keepdims=True)
    q1 = u[1] @ hist @ means
    q2 = p @ means[k] @ u[1]
    a = ((u @ r) ** 2).mean(axis=1)
    # For each X conditional on Y,Y' the common-seed covariance is
    # 1-mm'-|m-m'|. For monotone m the absolute term telescopes.
    actual = means[k]
    assert np.all(np.diff(actual, axis=1) >= 0)
    b = 2 * np.diff(p @ actual) @ (np.cumsum(u[1:], axis=1)[:, :-1] ** 2).T
    b -= p @ ((actual @ u[1:].T) ** 2)
    b = np.r_[a.sum(), np.maximum(b, 0)]
    t = 1 - p @ (actual * actual) @ p
    return q1, q2, a, b, t


def score(q1, q2, a, b, t, r, powers, final=False):
    y = powers @ np.column_stack([a, b])
    x = np.r_[q1**2 * r, q1**2 + q2**2 * r[1:]]
    z = np.r_[y[:, 0], y[1:, 1]]
    if final:
        z[-1] = t
    z[0] = 0
    hull = []
    for i in range(len(x)):
        while len(hull) > 1:
            j, k = hull[-2:]
            if (z[k] - z[j]) * (x[i] - x[k]) < (z[i] - z[k]) * (x[k] - x[j]):
                break
            hull.pop()
        hull.append(i)
    return float(np.sqrt(np.maximum(0, np.diff(x[hull]) * np.diff(z[hull]))).sum())


def evaluate(n, d, levels, count):
    x, p, u = grid(n, d)
    r = 1 - np.linspace(1, 0, count + 1) ** 2
    powers = r[:, None] ** np.arange(d + 1)

    def solve(m, label):
        q1, q2, a, b, t = calc(m, p, u, d, levels)
        print(label, *map(float, [q1, q2, a.sum(), b.sum(), t,
                                  score(q1, q2, a, b, t, r, powers),
                                  score(q1, q2, a, b, t, r, powers, True)]))

    print("rule, q1, q2, T1 (partial), T2 (partial), T2, hull, hull plus last point")
    for r0, l, bet in [(0.79, 0.28, 0.30), (0.91, 0.145, 0.43), (0.93, 0.085, 0.48)]:
        v = x[:, None] * math.sqrt(r0) + x * math.sqrt(1 - r0) - 2 * l * erf(x / math.sqrt(2))
        h = np.zeros_like(x)
        for _ in range(45):
            m = np.clip((v - (2 * l * h)[:, None]) / (2 * bet), -1, 1)
            h = (h + m @ p) / 2
        solve(m, f"price({r0},{l},{bet})")
    for r0 in [0.825, 0.9, 0.96]:
        g = x[:, None] * math.sqrt(r0) + x * math.sqrt(1 - r0)
        m = np.sign(g) * np.interp(abs(g), [0, 0.727, 1.012, 1.168, 1.238],
                                    [0, 0.543, 0.765, 0.905, 1])
        solve(m, f"reference({r0})")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--n", type=int, default=512)
    parser.add_argument("--depth", type=int, default=1024)
    parser.add_argument("--levels", type=int, default=4096)
    parser.add_argument("--count", type=int, default=2048)
    opts = parser.parse_args()
    evaluate(opts.n, opts.depth, opts.levels, opts.count)
