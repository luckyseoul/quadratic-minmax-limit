"""Finite checks for the signed-disagreement comparison. All arithmetic is exact."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod

import pytest


def cube(n):
    return tuple(product((-1, 1), repeat=n))


def signing(n, bits):
    # Switching fixes the first row. Both orientations are checked below.
    a = [[int(i != j) for j in range(n)] for i in range(n)]
    for r, (i, j) in enumerate(combinations(range(1, n), 2)):
        if (bits >> r) & 1:
            a[i][j] = a[j][i] = -1
    return a


def energy(a, x, subset):
    return sum(a[i][j]*x[i]*x[j] for i, j in combinations(subset, 2))


def check_signing(n, bits):
    a = signing(n, bits)
    v = tuple(range(n))
    spins = cube(n)
    scores = {x: energy(a, x, v) for x in spins}
    widths = {}
    subsets = {}
    for mask in range(1 << n):
        u = tuple(i for i in v if mask & (1 << i))
        values = [energy(a, x, u) for x in spins]
        widths[u] = max(values)-min(values)
        k = len(u)
        # 2/pi exceeds 7/11.
        assert (11*widths[u])**2 >= 49*k*k*(k-1)
        subsets[u] = [t for j in range(k+1) for t in combinations(u, j)]
    pairs = Counter()
    for x, y in product(spins, repeat=2):
        d = tuple((x[i]-y[i])//2 for i in v)
        same = tuple(i for i in v if d[i] == 0)
        fields = {i: sum(a[i][j]*d[j] for j in v) for i in same}
        assert scores[x]-scores[y] == 2*sum(x[i]*fields[i] for i in same)
        for s in (-1, 1):
            delta = widths[v]-s*(scores[x]-scores[y])
            for u in subsets[same]:
                assert delta+2*s*sum(x[i]*fields[i] for i in u) >= widths[u]
            errors = [i for i in same if s*x[i]*fields[i] <= 0]
            k = len(errors)
            assert (11*delta)**2 >= 49*k*k*(k-1)
            if delta == 0:
                assert k <= 1 and all(fields[i] == 0 for i in errors)
                pairs[s, d] += 1
    assert 1 <= max(pairs.values()) <= 1+n%2
    exact_count = list(scores.values()).count(max(scores.values()))
    exact_count *= list(scores.values()).count(min(scores.values()))
    assert sum(pairs.values()) == 2*exact_count
    assert exact_count**2 <= 2**(3*n+2*(n%2))
    return max(pairs.values())


@pytest.mark.parametrize("part", range(8))
def test_every_pair_and_subset_through_five(part):
    for n in range(2, 6):
        for bits in range(part, 2**((n-1)*(n-2)//2), 8):
            check_signing(n, bits)


def test_two_decodings_are_possible_at_odd_order():
    # Two groups of size two, positive across, opposite inside.
    # The last vertex has one edge of each sign into each group.
    a = [[0, 1, 1, 1, 1], [1, 0, 1, 1, -1], [1, 1, 0, -1, 1],
         [1, 1, -1, 0, -1], [1, -1, 1, -1, 0]]
    bits = sum((a[i][j] < 0) << r for r, (i, j)
               in enumerate(combinations(range(1, 5), 2)))
    assert a == signing(5, bits)
    assert check_signing(5, bits) == 2


def entropy_product(counts):
    # For an integer counting measure of mass m, return exp(m * H).
    m = sum(counts.values())
    return F(m**m, prod(c**c for c in counts.values()))


@pytest.mark.parametrize("bits", [0, 1, 13, 39])
def test_conditional_means_and_information(bits):
    n = 5
    a = signing(n, bits)
    v = tuple(range(n))
    scores = {x: energy(a, x, v) for x in cube(n)}
    high = [x for x in scores if abs(scores[x]) >= max(map(abs, scores.values()))-2]
    for w in ((1,)*n, (0, 2, 0, 2, 2), (1, 3, 1, 3, 5)):
        # Each Y is equally likely given w. X depends on the field, even
        # at zero magnitudes. Nonuniform tie breaking may leak information.
        groups = defaultdict(list)
        disagrees = [Counter() for _ in v]
        for y in scores:
            x = max(high, key=lambda t: (sum(w[i]*y[i]*t[i] for i in v), t))
            d = tuple((x[i]-y[i])//2 for i in v)
            s = 1 if scores[x] >= 0 else -1
            groups[d, s].append((x, y))
            for i in v:
                disagrees[i][bool(d[i])] += 1
        conditional = F(1)
        sent = Counter()
        for key, pairs in groups.items():
            d, s = key
            mass = sent[key] = len(pairs)
            m = [F(sum(x[i] for x, y in pairs), mass) for i in v]
            mp = [F(sum(y[i] for x, y in pairs), mass) for i in v]
            assert all(m[i]-mp[i] == 2*d[i] and abs(m[i]) == abs(mp[i]) for i in v)
            for x, y in pairs:
                assert all(x[i]-m[i] == y[i]-mp[i] for i in v)
            assert mass*(energy(a, m, v)-energy(a, mp, v)) == sum(
                scores[x]-scores[y] for x, y in pairs)
            for i in v:
                conditional *= entropy_product(Counter(y[i] for x, y in pairs))
        count = 2**n
        revealed = sum(c[True] for c in disagrees)
        # Exponentiate the entropy bounds after multiplying by count.
        assert F(2**(n*count), conditional) <= entropy_product(sent)
        assert entropy_product(sent) <= 2**(count+revealed) * prod(
            entropy_product(c) for c in disagrees)


def test_extension_margins():
    c = F(8101, 10000)
    assert 4*F(381, 1000)*c**2 > 1
    a, b = (1-c/4)*F(7, 11), (1-c)*F(7, 11)
    lam = F(17, 8)
    assert 2*lam > a > 0
    exponential = sum((2*lam-a)**j/factorial(j) for j in range(24))
    assert (b-1/exponential)/lam > F(456, 10000)
    log2_upper = F(694, 1000)
    assert sum(log2_upper**j/factorial(j) for j in range(8)) > 2
    integral = F(22, 7)**2/12 + log2_upper*a + a*a/4 + a**3/24
    assert (b-F(2, 5)*integral/8)/8 > F(73, 10000)
