"""Local checks for NOTE_2026-12-13_ADAPTIVE_GAUSSIAN_FLOOR.

These test formulas and normalizations. No asymptotic assertion is inferred
from the example signing or from floating-point quadrature.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, erfc, exp, fsum, gamma, hypot, pi, sqrt
import unittest

from scripts import adaptive_gaussian_floor as cert


def simpson(f, lo, hi, n=20000):
    h = (hi-lo)/n
    parts = ((4 if i % 2 else 2)*f(lo+i*h) for i in range(1, n))
    return (f(lo)+fsum(parts)+f(hi))*h/3


def example():
    # A fixed signing with both triangle signs.
    edges = {(0, 1), (0, 6), (1, 2), (1, 3), (2, 7), (3, 4), (3, 5), (4, 7)}
    return [[0 if i == j else (-1 if tuple(sorted((i, j))) in edges else 1)
             for j in range(8)] for i in range(8)]


class AdaptiveGaussianTests(unittest.TestCase):
    def test_density_integrals(self):
        # Directly integrate the reflected density, without the primitives (14).
        for rational_s in (Q(1, 2), Q(5, 4), Q(3), Q(5)):
            s = float(rational_s)
            r = (341+1396*s+847*s*s)/(1000+1403*s+471*s*s)
            c = exp(-r)

            def density(z):
                a = z/s-s/2
                return (2*exp(-a*a/2)/(s*sqrt(2*pi))
                        - exp(z)*erfc((z/s+s/2)/sqrt(2))/2)

            a = simpson(lambda z: (exp(-2*z)-c*c)*density(z), 0, r)
            b = c*simpson(density, 0, r)
            b += simpson(lambda z: exp(-z)*density(z), r, 40)
            self.assertAlmostEqual(cert.lower(rational_s)/cert.S,
                                   sqrt(a)*b, delta=2e-11)

    def test_outward_endpoints(self):
        self.assertEqual(cert.normal(Q(0))[0], (cert.S//2, cert.S//2))
        for x in (Q(1, 4), Q(5, 2), Q(12)):
            left, density = cert.normal(-x)
            right, other = cert.normal(x)
            self.assertEqual(left, (cert.S-right[1], cert.S-right[0]))
            self.assertEqual(density, other)
        # Two consecutive alternating sums enclose exp(-3/5).
        v = term = Q(1)
        for i in range(1, 64):
            term *= Q(-3, 5*i)
            v += term
        lo, hi = cert.reciprocal(cert.positive_series(Q(3, 5)))
        self.assertLessEqual(Q(lo, cert.S), v)
        self.assertGreaterEqual(Q(hi, cert.S), v + term*Q(-3, 5*64))

    def test_conditional_covariance(self):
        A = example()
        n = len(A)
        indices = range(n)
        M = [[x/sqrt(n) for x in row] for row in A]
        w = [(i+2)/5 for i in indices]
        lam = [sqrt(sum((M[i][k]*w[k])**2 for k in indices)) for i in indices]
        for scale, sign in product((1, 23), (-1, 1)):
            b = [(i+1)/(10*scale) for i in indices]
            a = [sqrt(1-x*x) for x in b]
            rows = [[a[i]*(i == k)+sign*b[i]*M[i][k]*w[k]/lam[i]
                     for k in indices] for i in indices]
            for row in rows:
                self.assertAlmostEqual(sum(x*x for x in row), 1, places=14)
            for i, j in combinations(indices, 2):
                direct = sign*M[i][j]*(a[i]*w[i]*b[j]/lam[j]
                                      + a[j]*w[j]*b[i]/lam[i])
                shared = sum(M[i][k]*w[k]**2*M[k][j] for k in indices)
                expected = direct + shared*b[i]*b[j]/(lam[i]*lam[j])
                actual = sum(x*y for x, y in zip(rows[i], rows[j]))
                self.assertAlmostEqual(actual, expected, places=14)

    def test_triangle_sampling(self):
        A = example()
        n, t = len(A), 5
        signs = {frozenset((i, j, k)): A[i][j]*A[j][k]*A[k][i]
                 for i, j, k in combinations(range(n), 3)}
        totals = []
        for U in combinations(range(n), t):
            trace = sum(A[i][j]*A[j][k]*A[k][i] for i, j, k in product(U, repeat=3))
            totals.append(sum(x for T, x in signs.items() if T.issubset(U)))
            self.assertEqual(trace, 6*totals[-1])

        def prob(k):
            return Q(comb(t, k), comb(n, k))

        mean = Q(sum(totals), len(totals))
        self.assertEqual(mean, prob(3)*sum(signs.values()))
        var = sum((x-mean)**2 for x in totals)/len(totals)
        by_overlap = [0]*4
        for T, x in signs.items():
            for U, y in signs.items():
                by_overlap[len(T & U)] += x*y
        self.assertEqual(var, sum(x*(prob(6-j)-prob(3)**2)
                                  for j, x in enumerate(by_overlap)))
        self.assertGreater(var, 0)

    def test_phase_product(self):
        # Substitute t = 1-z^4 to remove the endpoint singularity in (19).
        K = simpson(lambda z: 4*z*z/(2-z**4)**0.25, 0, 1)/pi
        self.assertAlmostEqual(K, gamma(0.75)/(2*sqrt(pi)*gamma(1.25)), places=13)
        self.assertLess(K*K, 1/(2*pi))
        for tau in (-4, -0.5, 0, 0.5, 4):
            v = tau/pi
            roots = [(hypot(v, 2*K)+s*v)/2 for s in (-1, 1)]
            self.assertAlmostEqual(roots[0]*roots[1], K*K, places=14)
            for s, root in zip((-1, 1), roots):
                a, b = K/hypot(root, K), root/hypot(root, K)
                self.assertAlmostEqual(2*K*a*b+s*v*b*b, root, places=14)


if __name__ == "__main__":
    unittest.main()
