"""Exact arithmetic and local identities in the Gaussian shuffle bound.

No numerical integration, sign-matrix search, or inference of a limiting
statement. All decimals below denote rational numbers.
"""

from fractions import Fraction as Q
from math import factorial
import unittest


def positive_log_bounds(x):
    """For x >= 1, enclose log x via the atanh series and geometric tail."""
    if x < 1:
        raise ValueError("argument below one")
    y = (x-1)/(x+1)
    n = 16
    lo = 2*sum(y**(2*k+1)/(2*k+1) for k in range(n))
    return lo, lo + 2*y**(2*n+1)/((2*n+1)*(1-y*y))


def log_bounds(x):
    """Scale into [1, 2] before applying the series."""
    x = Q(x)
    if x <= 0:
        raise ValueError("nonpositive argument")
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    k = 0
    while x > 2:
        k += 1
        x /= 2
    a, b = positive_log_bounds(Q(2))
    c, d = positive_log_bounds(x)
    return k*a+c, k*b+d


def entropy(p):
    a, b = log_bounds(1/p)
    c, d = log_bounds(1/(1-p))
    return p*a+(1-p)*c, p*b+(1-p)*d


def exp_lower(x):
    return sum(Q(x)**k/factorial(k) for k in range(55))


def distance(line):
    return (Q("5.1")+25*(line-1))/10**6


class GaussianShuffleTests(unittest.TestCase):
    def test_translated_alphabet_envelopes(self):
        for c, s, t, b in [(1, 12, 24, 24), (2, 128, 576, 144),
                           (2, 512, 2304, 576)]:
            A = (1+c)**2
            self.assertEqual(A*s, 2*t)
            self.assertGreaterEqual(b, 2*A)
            self.assertGreater(exp_lower(b//2), c*10**5)

    def test_decoding_and_binary_gap(self):
        for z2, cap, size, loss in [(16, Q(".000068"), 17, Q(".00092")),
                                    (6, Q(".0163"), 3, Q(".095"))]:
            # Square the two-sided normal tail bound, using pi > 3.14.
            self.assertGreater(cap**2 * Q("3.14") * z2 * exp_lower(z2), 2)
            self.assertLess(entropy(cap)[1]+cap*log_bounds(size-1)[1], loss)
        self.assertLess(Q(".00092")+Q(".00001"), Q(".001"))
        self.assertGreater(entropy(Q(".4"))[0]/2, Q(".336"))
        self.assertLess(Q(".095")+24*Q(".01")+Q(".00001"), Q(".336"))
        self.assertEqual(1-Q(".01")/2, Q(".995"))

    def test_high_support(self):
        for start, end, rad, z, cap, cost in [
                (Q("1.06"), Q("1.2"), Q(".0032"), Q(".002"), Q(".505"), Q(".01364")),
                (Q("1.2"), Q(2), Q(".0055"), Q(".007"), Q(".508"), Q(".03668"))]:
            d = distance(end)
            self.assertLess(d, rad**2)
            self.assertLess(Q(".002")+1152*d, cost)
            self.assertGreater(entropy(z)[0], cost)
            self.assertLess(2*(1-start/2+rad), 1-z)
            # Bound (1+sqrt(2d))^2 / 2 by cap.
            self.assertGreater(cap-Q(1, 2)-d, 0)
            self.assertGreater((cap-Q(1, 2)-d)**2, 2*d)
            lhs = cap*(start/2-rad-z/2-cap)
            self.assertGreater(lhs, Q(".002")+1152*distance(start))
            self.assertGreater(cap/2, Q(1152*25, 10**6))

    def test_residue_budget(self):
        endpoint = Q("1.06")
        d = distance(endpoint)
        self.assertLess(8*(Q(".001")+2304*d), Q(".13"))
        self.assertLess(d, Q(".0027")**2)
        cap = Q(".127")
        self.assertGreater(8*cap-1-8*d, 0)
        self.assertGreater((8*cap-1-8*d)**2, 32*d)
        self.assertGreater(entropy(Q(".03"))[0], Q(".13"))
        self.assertGreater(Q(".97")/4, cap)
        self.assertLess(8*Q(".03")/(1-cap), Q(".28"))
        self.assertLess(cap/(2*(1-cap)), Q(".074"))
        self.assertEqual(distance(Q(".796")), 0)
        lo = Q(".796")/2-Q(".0027")
        hi = endpoint/2-Q(".0027")
        self.assertGreater(-log_bounds(1-lo)[1]-Q(".074"), 0)
        self.assertLess(-log_bounds(Q(".47"))[0]-Q(".074"), Q(".72"))
        g_lower = hi + (1-hi)*log_bounds(1-hi)[0]
        self.assertGreater(g_lower-Q(".074")*hi, Q(".134"))
        self.assertGreater(Q(8*2304*25, 10**6), Q(".36"))

    def test_disjoint_information(self):
        # Compare the KL of the one-hot/empty law to the formula in (12).
        masses = [Q(i, 80) for i in range(1, 9)]
        e = sum(masses)
        # Linear terms of g cancel. The negative coefficients need upper
        # log endpoints in the lower bound.
        lo, hi = (a*(1-e) for a in log_bounds(1-e))
        for u in masses:
            a, b = log_bounds(1-u)
            lo -= (1-u)*b
            hi -= (1-u)*a
        direct_lo = direct_hi = Q(0)
        for chosen, probability in enumerate(masses+[1-e]):
            product = Q(1)
            for i, u in enumerate(masses):
                product *= u if i == chosen else 1-u
            a, b = log_bounds(probability/product)
            direct_lo += probability*a
            direct_hi += probability*b
        self.assertLessEqual(lo, direct_hi)
        self.assertLessEqual(direct_lo, hi)
        self.assertLess(max(hi, direct_hi)-min(lo, direct_lo), Q(1, 10**13))

    def test_symmetric_transfer(self):
        t = Q(1, 20000)
        self.assertEqual(t/2, distance(2)-distance(1))
        left = distance(1)-t*t-Q(4, 10**6)
        self.assertGreater(left, 0)
        self.assertGreater(left**2, 9*t**3)
        self.assertEqual(Q(1, 2)-Q(1, 10**6), Q(".499999"))


if __name__ == "__main__":
    unittest.main()
