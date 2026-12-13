"""Local checks for NOTE_2026-12-12_STRICT_UPPER. No asymptotic inference."""

from collections import Counter
from itertools import chain, combinations_with_replacement, permutations, product
from math import e, factorial, log, prod, sqrt
import unittest

import numpy as np

from scripts.paley_structural_lift_family import paley_conference


def entropy(values):
    n = len(values)
    return sum(c / n * log(n / c) for c in Counter(values).values())


def sym_entropy(values):
    return entropy([sign * x for x in values for sign in (-1, 1)])


def multinomial(items):
    return factorial(len(items)) // prod(factorial(n) for n in Counter(items).values())


class StrictUpperTest(unittest.TestCase):
    def test_signed_orbit_and_joint_types(self):
        base = (0, 1, 1, 2)
        counts = Counter(tuple(x * s for x, s in zip(xs, signs))
                         for xs in permutations(base) for signs in product((-1, 1), repeat=4))
        self.assertEqual(len(counts), multinomial(base) * 2 ** 3)
        self.assertEqual(len(set(counts.values())), 1)
        types = Counter(tuple(sorted(zip(v[:2], v[2:]))) for v in counts)
        for pairs, count in types.items():
            self.assertEqual(count, multinomial(pairs))

    def test_split_identities(self):
        pairs = product((-1, 0, 1), repeat=2)
        sparse = ((0, 0),) * 99 + ((1, 0),)
        for law in chain(combinations_with_replacement(pairs, 4), [sparse]):
            parent = [z for pair in law for z in pair]
            # Omit the common divisor sqrt(2) in the children.
            u, v = zip(*((x + y, x - y) for x, y in law))
            h, h1, h2 = map(sym_entropy, (parent, u, v))
            f = 2 * h - entropy(law)
            b = h1 + h2 - entropy(list(zip(u, v)))
            p = 1 - parent.count(0) / len(parent)
            self.assertAlmostEqual(h1 + h2, 2 * h + b - f)
            self.assertGreaterEqual(min(f, b, h1 - h + f, h2 - h + f,
                                        h + b - h1, h + b - h2), -1e-12)
            self.assertGreaterEqual(f + b + 1e-12, p - 5 * (e - 1) * p**2)
            self.assertEqual(sum(x*x for x in u + v), 2 * sum(x*x for x in parent))
            if abs(b) < 1e-12:
                self.assertEqual(2 * max(map(abs, parent)), max(map(abs, u)) + max(map(abs, v)))

    def test_leaf_partitions_and_subtree_energy(self):
        rng = np.random.default_rng(13)
        C = paley_conference(5)
        k = 3
        K = 2**k
        L = K * len(C)

        def visit(rows, depth):
            shuffled = rows[rng.permutation(len(rows))] * rng.choice([-1, 1], (len(rows), 1))
            np.testing.assert_array_equal(abs(shuffled).sum(axis=0), np.ones(L))
            if depth == k:
                out = C @ shuffled
            else:
                x, y = np.split(shuffled, 2)
                out = np.vstack((visit(x + y, depth + 1), visit(x - y, depth + 1)))
            np.testing.assert_array_equal(out.T @ out, 5 * 2**(k - depth) * (rows.T @ rows))
            return out

        raw = visit(np.eye(L, dtype=int), 0)
        self.assertEqual(set(raw.ravel()), {-1, 0, 1})
        for axis in (0, 1):
            np.testing.assert_array_equal((raw == 0).sum(axis=axis), np.full(L, K))
        B = raw + (raw == 0)
        error = B / sqrt(L) - raw / sqrt(L - K)
        self.assertLessEqual(np.linalg.norm(error, 2), 1 - sqrt(1 - K / L) + K / sqrt(L) + 1e-12)

    def test_corner_barrier(self):
        L, r = 42, 4
        Q = paley_conference(L - 1) / sqrt(L - 1)
        U = Q[:, :r]
        delta = 2 / (L - r)
        M = np.zeros((r, r))
        used = []
        for j in range(r):
            beta = (r + j) * delta
            G = np.linalg.inv((beta + delta) * np.eye(r) - M)
            D = np.trace(np.linalg.inv(beta * np.eye(r) - M) - G)
            scores = np.diag(U @ (G + G @ G / D) @ U.T).copy()
            self.assertLessEqual(scores.sum(), L - r + 1e-10)
            scores[used] = np.inf
            i = scores.argmin()
            self.assertLess(scores[i], 1)
            used.append(i)
            M += np.outer(U[i], U[i])
            slack = (beta + delta) * np.eye(r) - M
            self.assertGreater(np.linalg.eigvalsh(slack).min(), 0)
            self.assertLessEqual(np.trace(np.linalg.inv(slack)), 1 / delta + 1e-10)
        self.assertLess(np.linalg.norm(U[used], 2), 2 * sqrt(r / (L - r)))

    def test_three_group_identity_on_whole_cube(self):
        # a = r = 2. Use a nonsymmetric B and a nonconstant missing corner.
        B = np.array([[1, -1, 1, 1], [1, 1, -1, 1], [-1, 1, 1, -1], [1, 1, 1, 1]])
        S = np.array([[0, 1], [1, 0]])
        T = paley_conference(5)[:4, :4]
        plus, minus = [1, 1], [1, -1]
        D = np.kron(S, np.outer(plus, plus)) + np.kron(np.eye(2, dtype=int), S)
        P = np.kron(B[:2, :2], np.outer(minus, minus))
        R = np.kron(B[:2, 2:], np.outer(minus, minus))
        H = np.kron(B[2:, :2], np.outer(plus, minus))
        A = np.block([[D, P, R], [P.T, D, H.T], [R.T, H, T]])
        np.testing.assert_array_equal(abs(A), np.ones_like(A) - np.eye(12))
        np.testing.assert_array_equal(A, A.T)
        x = np.array(list(product((-1, 1), repeat=12)))
        left, right = x[:, ::2], x[:, 1::2]
        p, s, c = np.split((left + right) // 2, 3, axis=1)
        v, w, d = np.split((left - right) // 2, 3, axis=1)
        z, y = np.hstack((v, c)), np.hstack((w, d))

        def form(lvec, matrix, rvec):
            return ((lvec @ matrix) * rvec).sum(axis=1)

        rhs = 4 * (form(p, S, p) + form(s, S, s)) + 8 * (form(z, B, y) - form(c, B[2:, 2:], d))
        rhs += form(x[:, 8:], T, x[:, 8:]) + 2 * (left * right)[:, :4].sum(axis=1)
        np.testing.assert_array_equal(form(x, A, x), rhs)

    def test_margin_including_threshold(self):
        # Hypothetical parameters to exercise the algebra only.
        tau = 1 / 625
        self.assertLess(tau + 3 * sqrt(tau), 1 / 8)
        for t in (0.9 * tau, tau):
            self.assertLess(2 / sqrt(1 - t) + 1 / sqrt(2), 3)
            for u in (0, 0.5 - t - 1e-6, 0.5 - t, 1, 2 - 2*t):
                margin = 2 * (1 - t/2)**1.5 - ((2 - 2*t - u) * sqrt(1 - t) + u + t)
                self.assertGreaterEqual(margin + 1e-14, (1 - u)*t/2 - t*t)
                margin += tau * (u + t >= 0.5) - 3 * t**1.5
                self.assertGreaterEqual(margin, tau / 16)
                self.assertGreaterEqual(2 * margin / (4 - 2*t)**1.5, tau / 64)


if __name__ == "__main__":
    unittest.main()
