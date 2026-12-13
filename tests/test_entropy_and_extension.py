"""Finite checks for the conditional entropy and vertex extension argument."""

from fractions import Fraction as F
from itertools import combinations, product
from math import cosh, exp, factorial, log, prod
from unittest import TestCase, main


I = tuple(range(6))
NEG = {(0, 1), (0, 3), (1, 2), (1, 5), (2, 4), (3, 4)}
A = [[0 if i == j else -1 if tuple(sorted((i, j))) in NEG else 1
      for j in I] for i in I]


def q(x):
    return sum(A[i][j] * x[i] * x[j] for i, j in combinations(I, 2))


CUBE = list(product((-1, 1), repeat=len(I)))
TOP = max(map(lambda x: abs(q(x)), CUBE))
H = [x for x in CUBE if q(x) >= TOP - 4]


def slices(y):
    for j in range(len(y) + 1):
        yield from combinations(y, j)


def groups(indices):
    result = {}
    for x in H:
        result.setdefault(tuple(x[i] for i in indices), []).append(x)
    return result.values()


def entropy(rows, indices):
    counts = {}
    for x in rows:
        a = tuple(x[i] for i in indices)
        counts[a] = counts.get(a, 0) + 1
    return sum((k / len(rows)) * log(len(rows) / k) for k in counts.values())


class EntropyAndExtension(TestCase):
    def test_replacement_law(self):
        # Exact expectation, including inactive pairs and the common fair sign.
        for rows in groups((0, 1)):
            m = [F(sum(x[i] for x in rows), len(rows)) for i in I]
            total = gain = mass = F(0)
            for active in slices(I):
                p = prod(1 - abs(b) if i in active else abs(b)
                         for i, b in enumerate(m))
                if not p:
                    continue
                mass += p
                best = max(([x[i] if i in active else 0 for i in I]
                            for x in CUBE), key=q)
                gain += p * q(best)
                for sign in (-1, 1):
                    y = [sign * best[i] if i in active else
                         1 if m[i] > 0 else -1 for i in I]
                    total += p * q(y) / 2
            self.assertEqual(mass, 1)
            self.assertEqual(total, q(m) + gain)
            self.assertLessEqual(total, TOP)

    def test_reveal_identities_and_covariance(self):
        deficits = []
        increments = []
        for j in range(len(I)):
            options = list(combinations(I, j))
            d = inc = 0.0
            for obs in options:
                left = [i for i in I if i not in obs]
                r = len(left)
                for rows in groups(obs):
                    p = len(rows) / (len(H) * len(options))
                    e = {i: entropy(rows, [i]) for i in left}
                    d += p * (log(2) - sum(e.values()) / r)
                    pairs = list(combinations(left, 2))
                    for i, k in pairs:
                        mi = e[i] + e[k] - entropy(rows, (i, k))
                        cov = (sum(x[i] * x[k] for x in rows) / len(rows)
                               - sum(x[i] for x in rows) * sum(x[k] for x in rows)
                               / len(rows) ** 2)
                        self.assertGreaterEqual(mi + 1e-12, cov ** 2 / 2)
                        inc += p * mi / len(pairs)
            deficits.append(d)
            increments.append(inc)
        self.assertAlmostEqual(sum(deficits), len(I) * log(2) - log(len(H)))
        for a, b, change in zip(deficits, deficits[1:], increments):
            self.assertAlmostEqual(b - a, change)

    def test_two_flips(self):
        for x in CUBE:
            s = 1 if q(x) >= 0 else -1
            gap = TOP - s * q(x)
            w = [s * x[i] * sum(A[i][j] * x[j] for j in I) for i in I]
            for active in slices(I):
                cost = sum(w[i] for i in active)
                restricted = [a if i in active else 0 for i, a in enumerate(x)]
                value = s * q(restricted)
                self.assertGreaterEqual(4 * value, 2 * cost - 2 * TOP + gap)
                for values in product((-1, 1), repeat=len(active)):
                    y = [0] * len(I)
                    for i, b in zip(active, values):
                        y[i] = b * x[i]
                    self.assertGreaterEqual(cost, value + s * q(y) - gap)

    def test_magnitude_conditioning_including_ties(self):
        lam = 0.7
        for magnitudes in ((0, 2, 2, 0, 0, 2), (3, 1, 3, 1, 1, 1)):
            x = H[0]
            empirical = sum(exp(lam * sum(a * b * c for a, b, c in
                                          zip(x, y, magnitudes)))
                            for y in CUBE) / len(CUBE)
            self.assertAlmostEqual(empirical, prod(cosh(lam * z) for z in magnitudes))

    def test_numerical_margins(self):
        w = F(2, 15)
        integral = F(1, 20) + (5 * w - 1) / (20 * (1 - w) ** 5)
        self.assertLess(integral, 8 / (5 * F(22, 7) ** 4))
        d = F(5, 6) * w * w / 2
        self.assertEqual(d, F(1, 135))
        self.assertGreater(sum(F(7 ** j, factorial(j)) for j in range(16)), 1000)
        self.assertGreater((d - F(1, 1000)) / F(7, 2), F(1, 550))
        self.assertEqual((d - F(2, 5 * 108)) / 108, F(1, 29160))
        self.assertGreater(F(15, 16) * F(79, 400) - F(3, 32), F(9, 100))
        self.assertGreater(F(99, 100) / (20 * F(3, 2)) - F(153, 10000), F(1, 100))


if __name__ == "__main__":
    main()
