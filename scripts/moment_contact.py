"""Exact rational bounds for the per-spin moment game, for given candidates.

The search for a law and prices is separate. Everything here uses integers.
Signed rows are masks of negative entries. Spins are unsigned bit patterns
with a set bit for a negative coordinate. The last spin is fixed to +1.
"""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

GAMES = Path("evidence/deletion_game_20261215/exact")
UNIT = 10**7
MASS = 10**9


def matrix(rows):
    n = len(rows)
    assert all(0 <= r < 1 << n and not (r >> i) & 1 for i, r in enumerate(rows))
    a = [[(1 - 2 * (r >> j & 1)) if j != i else 0 for j in range(n)]
         for i, r in enumerate(rows)]
    assert a == list(map(list, zip(*a)))
    return a


def source():
    """Reuse the prior complete list of hard minimizers, including ties."""
    for n in range(4, 11):
        doc = json.loads((GAMES / f"games_{n}.json").read_text())
        data = doc["rates"][0]
        assert doc["n"] == n and data["q"] == [0, 1] and data["den"] == 1
        assert sorted(data["indices"]) == sorted(g["idx"] for g in data["games"])
        for g in data["games"]:
            assert data["min"] == g["clean_score"] == doc["zero_min"]
            assert len(g["masks"]) == n
            yield n, g["idx"], g["clean_score"], matrix(g["masks"])


def minor(a, i):
    return [row[:i] + row[i+1:] for row in a[:i] + a[i+1:]]


def qform(a, y):
    return sum(a[i][j]*y[i]*y[j] for i, j in combinations(range(len(a)), 2))


def fields(a, mask, s):
    n = len(a)
    x = [1 - 2*(mask >> i & 1) for i in range(n)]
    return [s*x[i]*sum(c*t for c, t in zip(row, x)) for i, row in enumerate(a)]


def hard(a):
    n = len(a)
    return max(abs(sum(fields(a, x, 1))) for x in range(1 << (n-1))) // 2


def primal(a, p, law):
    """Atom = [integer mass / MASS, orientation, vector in UNITs]."""
    n = len(a)
    assert sum(m for m, _, _ in law) == MASS
    assert all(type(m) is int and m > 0 and s in (-1, 1)
               and len(x) == n and all(type(t) is int for t in x)
               for m, s, x in law)
    for sign in (-1, 1):
        assert p*p*sum(m for m, s, _ in law if s == sign) >= MASS
    for j in range(n):
        assert sum(m*abs(x[j])**p for m, _, x in law) <= MASS*UNIT**p
    top = sum(m*s*qform(a, x) for m, s, x in law)
    return Fraction(top, MASS*UNIT**2)


def dual(a, p, prices, steps=12):
    """Upper bound by ruling out or enclosing every orthant of each sign.

    Use grid bounds H/D on |x_i|. Price i is prices[i]/UNIT.
    At a penalized maximum, all magnitudes are positive and
    d_i |x_i|^(p-1) equals signed row i against the magnitudes.
    For i at minimum and j at maximum, the 2x2 Hessian minor implies
    1 <= (p-1)^2 d_i |x_i|^(p-2) (n-1).
    """
    n = len(a)
    assert 3 <= n <= 16 and 4 <= p <= 1024 and len(prices) == n
    assert all(type(d) is int and d > 0 for d in prices)
    D = UNIT
    # Integer roots. The floating guess affects speed only. Bracket both
    # sides explicitly before admitting a root bound.
    def root(v, w, power):
        if v <= 0:
            return 0
        guess = int(D*(v/w)**(1/power))
        target = v*D**power
        while w*guess**power > target:
            guess -= 1
        while w*(guess+1)**power <= target:
            guess += 1
        return guess

    lo = root(UNIT, (p-1)**2 * max(prices)*(n-1), p-2)
    hi = 1 + root((n-1)*UNIT, min(prices), p-2)
    assert 0 < lo <= hi
    # For each surviving box, around a center c, bound the linear
    # part minus the separable penalty by Young's inequality. Cap the
    # quadratic remainder by sum_{i<j} rho_i rho_j.
    def upper(b, lower, higher):
        center = [(x+y)//2 for x, y in zip(lower, higher)]
        radii = [h-x for x, h in zip(center, higher)]
        z = -p*qform(b, center) + p*sum(t*u for t, u in combinations(radii, 2))
        for row, d in zip(b, prices):
            g = sum(x*y for x, y in zip(row, center))
            if g > 0:
                z += (p-1)*g*(1 + root(g, d, p-1))
        return z   # units 1 / (p D^2)

    def orientation(s):
        best = 0
        possible = 0
        for mask in range(1 << (n-1)):
            x = [1 - 2*(mask >> j & 1) for j in range(n)]
            b = [[s*c*x[i]*x[j] for j, c in enumerate(row)]
                 for i, row in enumerate(a)]
            lower, higher = [lo]*n, [hi]*n
            for _ in range(steps):
                changed = False
                for i, (row, d) in enumerate(zip(b, prices)):
                    h = sum(u if t > 0 else -l if t < 0 else 0
                            for t, l, u in zip(row, lower, higher))
                    if h <= 0:
                        break
                    l = sum(l if t > 0 else -u if t < 0 else 0
                            for t, l, u in zip(row, lower, higher))
                    u1 = min(higher[i], 1+root(h, d, p-1))
                    l1 = max(lower[i], root(l, d, p-1))
                    if u1 < l1:
                        break
                    changed |= l1 != lower[i] or u1 != higher[i]
                    lower[i], higher[i] = l1, u1
                else:
                    if changed:
                        continue
                    possible += 1
                    best = max(best, upper(b, lower, higher))
                    break
                break  # excluded
            else:
                possible += 1
                best = max(best, upper(b, lower, higher))
        assert possible
        return best
    plus, minus = orientation(1), orientation(-1)
    W = p*p
    score = (W-1)*max(plus, minus) + min(plus, minus)
    return Fraction(score+W*D*sum(prices), W*p*D*D)


def check(a, p, proof):
    h = hard(a)
    lo = max(primal(a, p, proof["law"]), Fraction((p*p-1)*h, p*p))
    hi = dual(a, p, proof["prices"])
    assert lo <= hi
    return lo, hi
