"""Finite identities in the deletion proof. No search over signings."""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod
import unittest


N = 7
VERTICES = tuple(range(N))
NEGATIVE = {(0, 2), (0, 5), (1, 2), (1, 4), (1, 5), (2, 6), (3, 4), (4, 6)}
A = tuple(tuple(0 if i == j else
                -1 if tuple(sorted((i, j))) in NEGATIVE else 1
                for j in VERTICES) for i in VERTICES)


def subsets(vertices):
    for k in range(len(vertices) + 1):
        yield from combinations(vertices, k)


def spins(indices):
    for values in product((-1, 1), repeat=len(indices)):
        yield dict(zip(indices, values))


def score(x):
    return sum(A[i][j] * x[i] * x[j] for i, j in combinations(x, 2))


def field(i, x):
    return sum(A[i][j] * x[j] for j in x)


def norm(indices):
    return max(abs(score(x)) for x in spins(indices))


class DeletionAndPacking(unittest.TestCase):
    def test_face_count_at_every_threshold(self):
        top = norm(VERTICES)
        scores = sorted((abs(score(x)) for x in spins(VERTICES)), reverse=True)
        guarantees = []
        for deleted in subsets(VERTICES):
            kept = tuple(i for i in VERTICES if i not in deleted)
            x = max(spins(kept), key=lambda z: abs(score(z)))
            sigma = 1 if score(x) >= 0 else -1
            lower = 2 * abs(score(x)) - top - 2 * norm(deleted)
            guarantees.append(lower)
            for y in spins(deleted):
                self.assertGreaterEqual(sigma * score(x | y), lower)
        # Sorted domination is equivalent to (13) for all real h.
        for actual, lower in zip(scores, sorted(guarantees, reverse=True)):
            self.assertGreaterEqual(actual, lower)

    def test_both_completions(self):
        # Common denominator 8 for weights. All arithmetic stays integral.
        top = norm(VERTICES)
        for deleted in subsets(VERTICES):
            kept = tuple(i for i in VERTICES if i not in deleted)
            x = max(spins(kept), key=lambda z: abs(score(z)))
            sigma = 1 if score(x) >= 0 else -1
            w = {i: 8 - i for i in deleted}
            h = {i: field(i, x) for i in deleted}
            cost = sum(w[i] * abs(h[i]) for i in deleted)
            internal = max(abs(score({i: w[i] * y[i] for i in deleted}))
                           for y in spins(deleted))
            self.assertLessEqual(8 * cost, 64 * (top - abs(score(x))) + internal)
            costs = []
            for y in spins(deleted):
                if sigma * score(y) < 0:
                    continue
                if sigma * sum(h[i] * y[i] for i in deleted) < 0:
                    y = {i: -y[i] for i in deleted}
                self.assertGreaterEqual(sigma * score(x | y), abs(score(x)))
                local = sum(w[i] * abs(field(i, y)) for i in deleted)
                self.assertLessEqual(sum(w[i] * abs(field(i, x | y))
                                         for i in deleted), cost + local)
                costs.append(local)
            self.assertTrue(costs)
            self.assertLessEqual(min(costs) ** 2, (8 * 18) ** 2 * len(deleted) ** 3)

    def test_unequal_probabilities_and_bipartition(self):
        # A small nonuniform experiment with a deterministic coordinate.
        vertices = VERTICES[:4]
        p = F(1, 4)
        pi = (p, F(1, 3), F(1, 2), F(1))
        weights = [p / q for q in pi]

        def beta(rows, cols, w):
            return max(sum(w[i] * abs(sum(A[i][j] * w[j] * x[j] for j in cols))
                           for i in rows) for x in spins(cols))

        mean = [F(0)] * len(vertices)
        expected = F(0)
        for active in subsets(vertices):
            probability = prod(pi[i] if i in active else 1 - pi[i] for i in vertices)
            if not probability:
                continue
            w = [weights[i] if i in active else F(0) for i in vertices]
            for i in vertices:
                mean[i] += probability * w[i]
            full = beta(vertices, vertices, w)
            splits = sum(beta(left, tuple(i for i in vertices if i not in left), w)
                         for left in subsets(vertices))
            self.assertGreaterEqual(4 * splits, 2 ** len(vertices) * full)
            expected += probability * full
        self.assertEqual(mean, [p] * len(vertices))
        plain = beta(vertices, vertices, [1] * len(vertices))
        gap = max(F(0), expected / 4 - p * p * plain)
        self.assertLessEqual(gap ** 2, 8 * (p * len(vertices)) ** 3)

    def test_record_count_margin(self):
        b = F(19, 10)
        self.assertEqual((b - F(3, 2)) / b, F(4, 19))
        self.assertGreater(16 * (1 - b / 20) ** 5, F(11, 7) ** 5)

    def test_penalized_witness(self):
        def distance(x, y):
            differences = sum(x[i] != y[i] for i in VERTICES)
            return min(differences, N - differences)

        points = list(spins(VERTICES))
        scores = [abs(score(x)) for x in points]
        top = max(scores)
        for z, initial in zip(points, scores):
            # Multiply score by 2 so the penalty per flip can be 5/2.
            i = max(range(len(points)),
                    key=lambda j: 2 * scores[j] - 5 * distance(z, points[j]))
            x = points[i]
            self.assertGreaterEqual(scores[i], initial)
            self.assertLessEqual(5 * distance(x, z), 2 * (top - initial))
            for y, value in zip(points, scores):
                self.assertLessEqual(2 * (value - scores[i]), 5 * distance(x, y))


if __name__ == "__main__":
    unittest.main()
