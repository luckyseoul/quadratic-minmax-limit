"""Local checks of the two December 12 proofs, independent of pytest.

These target the new identities, not optimization or a search for signings.
Run from the repository root with python3 -m unittest discover -s tests
-p 'test_abelian_fourier_bound.py'. Only NumPy and the existing field helper
are needed.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from unittest import TestCase

import numpy as np

from scripts.paley_structural_lift_family import gf_elements, paley_conference


class PaleyIdentities(TestCase):
    def test_tail_constants(self):
        # 31/10 < pi < 22/7 and sqrt(3) > 5/3.
        self.assertGreater(8 / Fraction(22, 7) ** 2, Fraction(4, 5))
        upper_squared = 4 * Fraction(20, 31) ** 3 * Fraction(9, 5) ** 2
        self.assertLess(upper_squared, Fraction(15, 8) ** 2)
        self.assertLess(Fraction(15, 8) ** 4, 32 * Fraction(4, 5) ** 4)
        self.assertGreater(Fraction(5, 4) ** 16, 32)

    def test_projective_collisions_in_small_characteristic(self):
        # Reduction modulo 5 identifies distinct integer frequencies.
        # Scalar 2 is nonsquare in F_5 and remains so in F_125.
        vectors = list(product(range(5), repeat=3))
        good = {v for v in vectors if sum(x in (1, 4) for x in v) >= 2}
        self.assertTrue(good)
        for v in good:
            scales = {c for c in range(1, 5)
                      if tuple(c*x % 5 for x in v) in good}
            self.assertEqual(scales, {1, 4})
        # At exactly half, (1, 3) -> (2, 1) is a conflict.
        self.assertEqual(tuple(2*x % 5 for x in (1, 3)), (2, 1))

    def test_independent_phase_average_with_repeated_frequency(self):
        # Over F_125 take two copies of one additive coordinate and a
        # different third one. All 10^3 phase cells have the same measure.
        # For odd p=5 no sample 2*pi*j/(2p) hits a zero of cosine.
        points, _, _ = gf_elements(125)
        coords = np.array(points)[:, [0, 0, 1]]
        core = paley_conference(125)[1:, 1:]
        wave = np.array([1, 1, 1, -1, -1, -1, -1, -1, 1, 1])
        phases = np.array(list(product(range(10), repeat=3)))
        states = wave[(phases[:, None, :] + 2*coords) % 10].prod(axis=2)
        direct = ((states @ core) * states).sum() / len(states)

        # Squared discrete Fourier coefficients give the continuous
        # phase weights folded modulo 5 (check both phase parities).
        weights = abs(np.fft.fft(wave[::2])/5)**2
        np.testing.assert_allclose(weights, abs(np.fft.fft(wave[1::2])/5)**2)
        eigenvalues = np.fft.fftn(core[:, 0].reshape(5, 5, 5)).real
        predicted = 125 * sum(
            weights[i]*weights[j]*weights[k]*eigenvalues[(i+j) % 5, k, 0]
            for i, j, k in product(range(5), repeat=3)
        )
        self.assertGreater(abs(direct), 1)
        self.assertAlmostEqual(predicted, direct, places=9)

    def test_every_energy_level_including_nonextremal_levels(self):
        for q in (9, 13):
            C = paley_conference(q)
            n, edges = q+1, q*(q+1)//2
            states = np.ones((1 << q, n), dtype=np.int64)
            states[:, 1:] -= 2*((np.arange(1 << q)[:, None] >> np.arange(q)) & 1)
            energy = ((states @ C)*states).sum(axis=1)//2
            for t in np.unique(energy):
                level = states[energy == t]
                self.assertEqual(len(level), np.count_nonzero(energy == -t))
                gram = level.T @ level
                rhs = edges*np.eye(n, dtype=np.int64) + t*C
                np.testing.assert_array_equal(edges*gram, len(level)*rhs)


class AbelianBound(TestCase):
    def test_bounded_update_as_exact_laurent_polynomial(self):
        # Formal circle frequencies before mapping them into a finite group.
        f = {}
        for j in range(1, 5):
            increment = defaultdict(Fraction, {(0,)*(j-1): Fraction(1)})
            for a, x in f.items():
                for b, y in f.items():
                    increment[tuple(u+v for u, v in zip(a, b))] -= x*y
            f = {a+(0,): x for a, x in f.items()}
            for a, x in increment.items():
                for sign in (-1, 1):
                    f[a+(sign,)] = x/4
            for a in f:
                last = max(i for i, v in enumerate(a) if v)
                self.assertEqual(abs(a[last]), 1)
                self.assertTrue(all(abs(a[i]) <= 2**(last-i) for i in range(last)))
            mass = sum(x*x for x in f.values())
            self.assertGreaterEqual(mass, Fraction(j, j+8))
            self.assertLessEqual(mass, 1)

    def test_translation_average_for_noncayley_matrix(self):
        # An asymmetric edit to a real symmetric core breaks translation
        # invariance. The diagonal formula should survive translation averaging.
        n = 13
        A = paley_conference(n)[1:, 1:].copy()
        A[0, 1] *= -1
        A[1, 0] *= -1
        V = np.fft.fft(np.eye(n))
        symbol = V.conj().T @ A @ V / n
        self.assertGreater(abs(symbol[1, 2]), 0.01)
        f = np.zeros(n)
        for b in (1, 3, 5):
            f += (1-f*f)*V[:, b].real/2
        self.assertLessEqual(max(abs(f)), 1)
        c = V.conj().T @ f / n
        pred = n * (abs(c)**2 @ symbol.diagonal().real)
        direct = np.mean([np.roll(f, i) @ A @ np.roll(f, i) for i in range(n)])
        self.assertAlmostEqual(pred, direct, places=10)

    def test_deletions_edits_and_arbitrary_border(self):
        m, r, k = 9, 2, 3
        core = paley_conference(m)[1:, 1:]
        survivor = core[r:, r:].copy()
        for i, j in [(0, 2), (1, 4), (0, 5)]:
            survivor[i, j] *= -1
            survivor[j, i] *= -1
        Z = np.pad(survivor, ((r, 0), (r, 0)))
        squared = 8*k + r*(2*m-r-1)
        self.assertEqual(((Z-core)**2).sum(), squared)
        # The additive character basis of F_9 is the product basis.
        F = np.fft.fft(np.eye(3))
        U = np.kron(F, F)/3
        diff = (U.conj().T @ (Z-core) @ U).diagonal()
        self.assertLessEqual(np.vdot(diff, diff).real, squared + 1e-12)
        rows = np.array(list(product((-1, 1), repeat=m-r)))
        border = np.array([1, -1, -1, 1, -1, 1, 1])
        base = ((rows @ survivor)*rows).sum(axis=1)
        extended = np.pad(survivor, ((0, 1), (0, 1)))
        extended[-1, :-1] = extended[:-1, -1] = border
        scores = []
        for sign in (-1, 1):
            x = np.column_stack((rows, np.full(len(rows), sign)))
            scores.append(((x @ extended)*x).sum(axis=1))
        np.testing.assert_array_equal(scores[0] + scores[1], 2*base)
