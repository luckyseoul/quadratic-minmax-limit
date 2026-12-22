"""A second rational dual bound by subdivision and a separable quadratic cap.

No numerical optimizer is needed to replay this proof. D and prices are
integers in the convention of moment_contact. Values below, up to division
at the end, have denominator 2 p D^(p+1).
"""
from fractions import Fraction
from functools import lru_cache

from moment_contact import UNIT as D, qform


def enclose(a, p, prices, cut, max_depth=20):
    """Bound F(A) using the same dual prices on every orthant.

    cut is a proposed upper bound for *both* penalized orientation suprema,
    before adding the budget prices. A node that meets cut needs no split.
    If the cut is too low we return a valid upper bound anyway.
    """
    n = len(a)
    assert 3 <= n <= 10 and 4 <= p <= 64
    assert len(prices) == n and all(type(d) is int and d > 0 for d in prices)
    assert cut >= 0
    scale = 2*p*D**(p+1)
    bound = (cut.numerator*scale)//cut.denominator
    nodes = [0, 0, 0, 0]
    dp = D**(p-1)

    @lru_cache(maxsize=4096)
    def root(g, d):
        # floor D*(g/d)^(1/(p-1))
        if g <= 0:
            return 0
        z = int(D*(g/d)**(1/(p-1)))
        while d*z**(p-1) > g*dp:
            z -= 1
        while d*(z+1)**(p-1) <= g*dp:
            z += 1
        return z

    # At a maximum, the largest magnitude obeys
    # min(price)*max(y)^(p-2) <= n-1. Zero is a safe lower endpoint.
    hi = D
    while min(prices)*hi**(p-2) < (n-1)*dp:
        hi += D//16
    # Use any spectral cap chosen from a valid list. Checking PSD by
    # fraction-free Schur complements permits a lower cap than row sums.
    def psd(matrix):
        m = matrix
        while m:
            if any(row[i] < 0 for i, row in enumerate(m)):
                return False
            if m[0][0] == 0:
                if any(m[0]):
                    return False
                m = [row[1:] for row in m[1:]]
            else:
                m = [[m[0][0]*v-row[0]*t for v, t in zip(row[1:], m[0][1:])]
                     for row in m[1:]]
        return True
    L = next(l for l in range(1, n) if all(
        psd([[l if i == j else s*v for j, v in enumerate(row)]
             for i, row in enumerate(a)]) for s in (1, -1)))

    def upper(b, lo, hi):
        # Write y=c+u and use u'Bu <= L u'u. Bound each remaining
        # function h*t + L*t^2/2 - d*t^p/p on its own interval.
        c = [(x+y)//2 for x, y in zip(lo, hi)]
        z = p*dp*(L*sum(x*x for x in c)-2*qform(b, c))
        for j, row in enumerate(b):
            h = sum(x*y for x, y in zip(row, c))-L*c[j]
            d = prices[j]

            def value(t):
                return p*dp*(2*h*t+L*t*t)-2*d*t**p

            def slope(t):
                return (h+L*t)*dp - d*t**(p-1)

            # The derivative is concave and increasing up to its peak.
            # A maximum is at an endpoint or the last derivative zero.
            l, r = lo[j], hi[j]
            best = max(value(l), value(r))
            if slope(r) < 0 and L*dp < (p-1)*d*r**(p-2):
                # Test for t on the decreasing branch with slope <= 0.
                # This predicate becomes true exactly once. If there is
                # no root, the extra interval still gives a safe bound.
                while r-l > 1:
                    t = (l+r)//2
                    if slope(t) <= 0 and (p-1)*d*t**(p-2) >= L*dp:
                        r = t
                    else:
                        l = t
                # Round outwards. The linear term may be negative.
                best = max(best, p*dp*(2*h*(l if h < 0 else r)+L*r*r)-2*d*l**p)
            z += best
        return z

    def box(b, lo, hi, depth):
        nodes[0] += 1
        for _ in range(6):
            changed = False
            for i, (row, d) in enumerate(zip(b, prices)):
                low = sum(l if t > 0 else -u if t < 0 else 0
                          for t, l, u in zip(row, lo, hi))
                high = low+sum(h-l for h, l in zip(hi, lo))-(hi[i]-lo[i])
                if high <= 0:
                    nodes[1] += 1
                    return 0
                l, h = max(lo[i], root(low, d)), min(hi[i], 1+root(high, d))
                if l > h:
                    nodes[1] += 1
                    return 0
                changed |= (l, h) != (lo[i], hi[i])
                lo[i], hi[i] = l, h
            if not changed:
                break
        cap = upper(b, lo, hi)
        if cap <= bound:
            nodes[2] += 1
            return cap
        i = max(range(n), key=lambda j: hi[j]-lo[j])
        if not depth or hi[i]-lo[i] <= D//2000:
            nodes[3] += 1
            return cap
        mid = (lo[i]+hi[i])//2
        lh, hl = hi[:], lo[:]
        lh[i] = hl[i] = mid
        return min(cap, max(box(b, lo, lh, depth-1), box(b, hl, hi, depth-1)))

    signs = []
    for s in [1, -1]:
        best = 0
        for mask in range(1 << (n-1)):
            x = [1-2*(mask >> i & 1) for i in range(n)]
            b = [[s*v*x[j]*x[i] for j, v in enumerate(row)]
                 for i, row in enumerate(a)]
            best = max(best, box(b, [0]*n, [hi]*n, max_depth))
        signs.append(best)
    assert min(signs) > 0
    W = p*p
    top = Fraction((W-1)*max(signs)+min(signs), W*scale)
    return top + Fraction(sum(prices), p*D), nodes
