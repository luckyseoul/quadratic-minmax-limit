"""Finite checks of the transversal matching and column identities.

These do not test convergence or certify an asymptotic inequality.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from random import Random

import pytest


def design(q, n):
    assert n <= q + 1
    return [tuple((b + i * a) % q if i < q else a for i in range(n))
            for a, b in product(range(q), repeat=2)]


@pytest.mark.parametrize("q,n", [(2, 3), (3, 3), (3, 4), (5, 4), (5, 6), (7, 8)])
def test_global_sign_load_and_pairwise_orthogonality(q, n):
    lines = design(q, n)
    for i, j in combinations(range(n), 2):
        assert len({(l[i], l[j]) for l in lines}) == q*q

    rng = Random(12129)
    choices = (range(1 << (q*q)) if q < 4
               else [rng.getrandbits(q*q) for _ in range(256)])
    for choice in choices:
        selected = [l for j, l in enumerate(lines)
                    if ((choice >> j) & 1) == (2*choice.bit_count() >= q*q)]
        m = len(selected)
        # q^5 times the left side of (4), directly from site counts.
        counts = Counter((i, v) for l in selected for i, v in enumerate(l))
        error = sum((q*counts[i, v] - m)**2 for i in range(n) for v in range(q))
        assert error <= q*m*(q*q-m)
        if n == q+1:
            assert error == q*m*(q*q-m)
        h, b = F(2, 5), 2
        p = F(m, q*q)
        load = Counter()
        kept = 0
        for line in selected:
            good = [(i, v) for i, v in enumerate(line) if counts[i, v] <= (p+h)*q]
            if len(good) >= n-b:
                load.update(good)
                kept += 1
        assert max(load.values(), default=0)/(p+h) <= q
        assert F(kept, q*q) >= p-1/(4*(b+1)*h*h)


def quadratic(signs, x):
    return sum(c*x[i]*x[j] for (i, j), c in signs.items())


@pytest.mark.parametrize("seed", range(5))
def test_robust_orientation_deletion_quantifier(seed):
    rng = Random(900+seed)
    n, b = 6, 1
    signs = {ij: rng.choice([-1, 1]) for ij in combinations(range(n), 2)}
    scores = {}
    for removed in [(), *combinations(range(n), 1), *combinations(range(n), 2)]:
        states = product(*[[0] if i in removed else [-1, 1] for i in range(n)])
        values = list(map(lambda x: quadratic(signs, x), states))
        scores[removed] = (max(values), -min(values))
    # Use the board's own worst double deletion as a stronger reference
    # than the unrestricted order-four minimum. No optimization over boards.
    threshold = min(max(pair) for key, pair in scores.items() if len(key) == 2*b)
    assert max(min(value[j] for key, value in scores.items() if len(key) <= b)
               for j in [0, 1]) >= threshold


@pytest.mark.parametrize("width", [2, 3, 4, 5])
def test_load_on_a_specific_slot_with_mixed_supplies(width):
    # Given the central list, exactly one of its slots is fixed in advance.
    # At the other sites, each requested row has a random number of matches.
    distributions = [[(0, F(1, d)), (1, F(d-2, d)), (3, F(1, d))]
                     for d in range(3, 3+width)]
    a = [sum(v*p for v, p in d) for d in distributions]
    z = F(7, 29)
    expected_mass = expected_slot = F(0)
    for draw in product(*distributions):
        count, weight = zip(*draw)
        expected_mass += prod(weight)*prod(count)*z/prod(a)
        expected_slot += prod(weight)*prod(count[1:])*z/prod(a)
    assert expected_mass == z
    assert expected_slot == z/a[0]


@pytest.mark.parametrize("power", [1, 2, 4, 6])
def test_one_round_conditioning_including_dummy_deletions(power):
    # All proposal weights are multiples of 1/10. Choosing exp(-h/10)
    # rational allows full enumeration of the one-round distribution.
    vertices = set(range(4))
    edges = [{0, 1, 2}, {0, 2}, {1, 3}, {2, 3}]
    units = [1, 2, 3, 2]
    loads = [sum(d for e, d in zip(edges, units) if i in e) for i in range(4)]
    sizes = [*units, *(10-x for x in loads)]
    sets = [*edges, *({i} for i in range(4))]
    a = F(99, 100)**power
    theta = a**10
    survivor = Counter()
    isolated = Counter()
    expectation = Counter()
    for take in product([0, 1], repeat=len(sets)):
        prob = prod((1-a**d if hit else a**d) for hit, d in zip(take, sizes))
        touched = [e for e, hit in zip(sets, take) if hit]
        free = vertices.difference(*touched)
        for i in free:
            survivor[i] += prob
        for j, e in enumerate(edges):
            if take[j] and sum(bool(e & f) for f in touched) == 1:
                isolated[j] += prob
            for i in e:
                if (e-{i}) <= free:
                    expectation[i] += units[j]*prob*theta**(1-len(e))
    for i in vertices:
        assert survivor[i] == theta
        direct = sum(d*theta**(1-len(e))*a**sum(
            w for f, w in zip(sets, sizes) if (e-{i}) & f
        ) for e, d in zip(edges, units) if i in e)
        assert expectation[i] == direct >= loads[i]
    for j, e in enumerate(edges):
        mass = sum(d for f, d in zip(sets, sizes) if e & f)
        assert isolated[j] == (1-a**sizes[j])*a**(mass-sizes[j])
        assert isolated[j] >= sizes[j]*(1-a)*theta**len(e)


@pytest.mark.parametrize("seed", range(6))
def test_distinct_sources_and_within_site_energy(seed):
    rng = Random(571+seed)
    q, n = 3, 4
    lines = design(q, n)
    sites = list(product(range(n), range(q)))
    def bit():
        return rng.choice([-1, 1])
    rows = {(v, l): [bit() for _ in range(q)]
            for l in lines for v in enumerate(l)}
    signs = {l: {ij: bit() for ij in combinations(range(n), 2)} for l in lines}
    flips = {vl: bit() for vl in rows}
    neighborhood = {v: [l for l in lines if l[v[0]] == v[1]] for v in sites}
    fills = {v: {ij: bit() for ij in combinations(range(q), 2)} for v in sites}
    # Each site uses three majority inputs. The oriented line choice
    # varies and the same line has a separately chosen sign on each input.
    cross = inside = 0
    for bits in product([-1, 1], repeat=len(lines)):
        xi = dict(zip(lines, bits))
        x = {v: [1 if sum(flips[v, l]*rows[v, l][u]*xi[l]
                          for l in neighborhood[v]) > 0 else -1
                 for u in range(q)] for v in sites}
        inside += sum(quadratic(fills[v], x[v]) for v in sites)
        for l in lines:
            z = [sum(a*b for a, b in zip(x[v], rows[v, l])) for v in enumerate(l)]
            cross += quadratic(signs[l], z)
    # Magnitudes 1/2 at all three singletons, and the cubic has square 1/4.
    expected_cross = sum(quadratic(signs[l], [flips[v, l] for v in enumerate(l)])
                         for l in lines)*q*q
    expected_inside = 0
    for v in sites:
        cols = [rows[v, l] for l in neighborhood[v]]
        for y in [*cols, list(map(prod, zip(*cols)))]:
            expected_inside += quadratic(fills[v], y)
    assert cross*4 == (1 << len(lines))*expected_cross
    assert inside*4 == (1 << len(lines))*expected_inside


@pytest.mark.parametrize("seed", range(7))
def test_nontrivial_masks_have_same_expected_score_with_unused_lines(seed):
    q, n = 3, 4
    rng = Random(82+seed)
    lines = design(q, n)
    sites = list(product(range(n), range(q)))
    rows = {(v, l): [rng.choice([-1, 1]) for _ in range(q)]
            for l in lines for v in enumerate(l)}
    signs = {l: {ij: rng.choice([-1, 1]) for ij in combinations(range(n), 2)}
             for l in lines}
    # Each site picks a single assigned row, with no site using one
    # particular line. Each site masks out its other two coefficients.
    chosen = {v: rng.choice([l for l in lines[1:] if l[v[0]] == v[1]])
              for v in sites}
    chosen[(0, lines[1][0])] = chosen[(1, lines[1][1])] = lines[1]
    used = sorted(set(chosen.values()))
    total = masked = ghost = 0
    for bits in product([-1, 1], repeat=len(used)):
        xi = dict(zip(used, bits))
        for l in lines:
            raw = [xi[chosen[v]]*sum(a*b for a, b in zip(rows[v, l], rows[v, chosen[v]]))
                   for v in enumerate(l)]
            keep = [a if chosen[v] == l else 0 for v, a in zip(enumerate(l), raw)]
            total += quadratic(signs[l], raw)
            masked += quadratic(signs[l], keep)
            if l == lines[0]:
                ghost += quadratic(signs[l], raw)
    expected = q*q*sum(quadratic(signs[l], [int(chosen[v] == l)
                                             for v in enumerate(l)]) for l in lines)
    assert total == masked == expected*(1 << len(used))
    assert ghost == 0


@pytest.mark.parametrize("q,k", [(3, 1), (4, 2), (5, 3), (6, 3)])
def test_empirical_support_is_a_maximum_over_actual_spins(q, k):
    rng = Random(984+q)
    rows = [[rng.choice([-1, 1]) for _ in range(q)] for _ in range(q)]
    for chosen in combinations(rows, k):
        for v in product([-1, 1, 2], repeat=k):
            empirical = sum(abs(sum(a*b for a, b in zip(column, v)))
                            for column in zip(*chosen))
            assert empirical == max(
                sum(a*sum(b*c for b, c in zip(row, spin))
                    for row, a in zip(chosen, v))
                for spin in product([-1, 1], repeat=q))
