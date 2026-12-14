"""Exact finite checks for NOTE_2026-12-14_FOURIER_SIGN_GRAMS.

All score computations and pruning bounds use integers. No test establishes
an assertion at unbounded order.
"""

from fractions import Fraction as F
from itertools import product
import unittest

import numpy as np


def filling(a, b):
    """Upper triangle, zero-based vertex numbers. Products are modulo 2^32."""
    mask = 2**32 - 1
    z = ((125 * a + b + 1) * 0x9E3779B9) & mask
    z = ((z ^ (z >> 16)) * 0x7FEB352D) & mask
    z = ((z ^ (z >> 15)) * 0x846CA68B) & mask
    return 1 if z >= 2**31 else -1


def matrices():
    vertices = list(product(range(5), repeat=3))
    ideal = np.zeros((125, 125), dtype=np.int64)
    signed = np.zeros_like(ideal)
    chi = (0, 1, -1, -1, 1)
    for a, (i, x, y) in enumerate(vertices):
        for b in range(a + 1, 125):
            j, u, v = vertices[b]
            r, s, c = x - u, y - v, j - i
            if i == j:
                value = chi[(r*r - 2*s*s) % 5]
            else:
                disc = chi[(r*r - 4*c*s) % 5]
                ideal[a, b] = ideal[b, a] = chi[c] * (disc + int(r == 0))
                value = chi[c] * (1 if r == 0 else disc)
                if value == 0:
                    value = filling(a, b)
            signed[a, b] = signed[b, a] = value
    return ideal, signed


def signs(masks):
    return np.array([2*((z >> bit) & 1) - 1 for z in masks for bit in range(25)],
                    dtype=np.int64)


def directional_rows():
    directions = [(1, 0)] + [(k, 1) for k in range(5)]
    rows = [[2*((mask >> ((h*x + k*y) % 5)) & 1) - 1
             for x, y in product(range(5), repeat=2)]
            for h, k in directions for mask in range(32)]
    return np.unique(np.array(rows, dtype=np.int64), axis=0)


def certify_upper(matrix, rows, cap):
    """Disprove existence of a directional assignment with |Q| > cap.

    At depth i the arrays 'single' absorb all edges to fixed earlier
    vertices. To bound the suffix, charge each remaining pair (j,k)
    to j < k and maximize its k endpoint independently. Then maximize
    each j. The current choice at i is kept exact during this bound.
    """
    pair = np.empty((5, 5, len(rows), len(rows)), dtype=np.int64)
    for i, j in product(range(5), repeat=2):
        block = matrix[i*25:(i+1)*25, j*25:(j+1)*25]
        pair[i, j] = rows @ block @ rows.T

    for orientation in (1, -1):
        p = orientation * pair
        unary = np.stack([np.diag(p[j, j]) // 2 for j in range(5)])
        credit = np.zeros_like(unary)
        for j in range(5):
            for k in range(j+1, 5):
                credit[j] += p[j, k].max(axis=1)

        def visit(i, score, single):
            upper = score + single[0].copy()
            for j in range(i+1, 5):
                upper += (p[i, j] + single[j-i] + credit[j]).max(axis=1)
            # Negating every spin fixes the first spin at -1 without loss.
            if i == 0:
                upper = np.where(rows[:, 0] == -1, upper, -10**9)
            if i == 3:  # The only later variable has no outgoing terms.
                if int(upper.max()) > cap:
                    raise AssertionError((orientation, int(upper.max()), cap))
                return
            for a in np.flatnonzero(upper > cap):
                visit(i+1, score + single[0, a],
                      single[1:] + p[i, i+1:, a, :])

        visit(0, 0, unary)


def interpolate(times, values):
    """Lagrange interpolation in ascending powers using rational arithmetic."""
    out = [F(0)] * len(times)
    for t, y in zip(times, values):
        v = [F(y)]
        for u in times:
            if u != t:
                v = [(a-u*b)/(t-u) for a, b in zip([0]+v, v+[0])]
        out = [a+b for a, b in zip(out, v)]
    return np.array(out, dtype=object)


class FourierSignTests(unittest.TestCase):
    def test_ideal_and_complete_gaps(self):
        ideal, signed = matrices()
        rows = directional_rows()
        self.assertEqual(len(rows), 182)
        self.assertTrue(np.array_equal(signed, signed.T))
        self.assertTrue(np.array_equal(abs(signed), 1-np.eye(125, dtype=np.int64)))
        # The first score uses the ideal kernel. Its line bound is 4*5^3.
        z = signs([0x169c178, 0xfb2739, 0xe574bd, 0x62fa9c, 0x474252])
        self.assertEqual(int(z @ ideal @ z), 2*624)
        # A matching lower witness for the complete directional upper bound.
        w = signs([0x6318c6, 0xc6318c, 0x19ce739, 0x19ce739, 0x739ce7])
        self.assertTrue(all(np.any(np.all(rows == r, axis=1))
                            for r in w.reshape(5, 25)))
        self.assertEqual(int(w @ signed @ w), 2*996)
        certify_upper(signed, rows, 996)
        x = signs([0x19ce739, 0x1c5d976, 0x6318c6, 0xc314c6, 0x198e9b9])
        self.assertEqual(int(x @ signed @ x), 2*1008)
        self.assertEqual(int(x @ ideal @ x), 2*576)

    def test_kernel_group_and_lines(self):
        for q in (3, 5, 7):
            xy = list(product(range(q), repeat=2))
            e = np.eye(q*q, dtype=np.int64)
            chi = [0 if j == 0 else 1 if pow(j, (q-1)//2, q) == 1 else -1
                   for j in range(q)]
            kernels = [q*e]
            for c in range(1, q):
                kernel = np.array([
                    [chi[((x-u)**2 - 4*c*(y-v)) % q] + int(x == u)
                     for u, v in xy] for x, y in xy], dtype=np.int64)
                kernels.append(kernel)
                for a, b in [(1, 0)] + [(j, 1) for j in range(q)]:
                    bins = [(a*x+b*y) % q for x, y in xy]
                    f = np.eye(q, dtype=np.int64)[bins]
                    shift = c*a*a*b % q
                    self.assertTrue(np.array_equal(kernel @ f, q*np.roll(f, shift, axis=1)))
            for c, d in product(range(q), repeat=2):
                self.assertTrue(np.array_equal(kernels[c].T @ kernels[d],
                                               q*kernels[(d-c) % q]))

    def test_affine_pencils_and_slab_inverse(self):
        times = [-3, 0, 2, 7]
        n = len(times)
        masses = [[F(k, 12) for k in row] for row in
                  [(3, 4, 5), (9, 1, 2), (2, 8, 2), (1, 1, 10)]]
        e = np.eye(n, dtype=object)
        vertex = np.array([F(i+1, 11) for i in range(2*n+1)], dtype=object)
        for r in range(3):
            p = interpolate(times, [m[r] for m in masses])
            b = interpolate(times, [sum(m[:r]) for m in masses])
            w = list(p) + [F(0)]*n
            moments = []
            for t, row in zip(times, masses):
                ell = np.array([t**j for j in range(n)], dtype=object)
                shift = np.eye(n, k=1, dtype=object)
                L = e-t*shift
                inv = sum(t**j * np.eye(n, k=j, dtype=object) for j in range(n))
                E = np.array([[-w[j+k] + t*w[j+k+1] for k in range(n)]
                              for j in range(n)], dtype=object)
                self.assertTrue(np.array_equal(ell @ E, -p))
                self.assertTrue(np.array_equal(ell @ L, e[0]))
                self.assertEqual(-(-p @ ell), row[r])  # Schur complement
                x, u, v = vertex[0], vertex[1:n+1], vertex[n+1:]
                X, Y, Z = u[0]-p@v, e[0]*x+L.T@v, -p*x+L@u+E@v-b
                moments.append(np.r_[X, Y, Z])
                left = sum(row[:r])
                sheared = ((X % 1) - ell @ (Z % 1)) % 1
                recovered_x = (sheared-left)/row[r]
                recovered_v = (inv.T @ (Y % 1 - e[0]*recovered_x)) % 1
                recovered_u = (inv @ (Z % 1+p*recovered_x-E@recovered_v+b)) % 1
                self.assertTrue(np.array_equal(vertex, np.r_[recovered_x, recovered_u,
                                                             recovered_v]))
            for j in (2, 3):
                self.assertTrue(np.array_equal(
                    (times[1]-times[0])*(moments[j]-moments[0]),
                    (times[j]-times[0])*(moments[1]-moments[0])))


if __name__ == "__main__":
    unittest.main()
