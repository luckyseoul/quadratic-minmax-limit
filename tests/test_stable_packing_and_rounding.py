"""Exact checks of the deterministic inequalities in the packing argument."""

from fractions import Fraction as F
from itertools import combinations, product
from unittest import TestCase, main


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def subtract(x, y):
    return tuple(a - b for a, b in zip(x, y))


def project(x, v):
    scale = F(dot(x, v), dot(v, v))
    return tuple(a - scale * b for a, b in zip(x, v))


class StablePackingAndRounding(TestCase):
    def test_stable_deficits_for_one_fixed_host(self):
        n = 7
        minus = {(0, 3), (0, 4), (1, 4), (1, 6), (2, 3), (3, 6), (4, 5)}
        a = [[0 if i == j else -1 if tuple(sorted((i, j))) in minus else 1
              for j in range(n)] for i in range(n)]
        states = {}
        stable = {}
        for tail in product((-1, 1), repeat=n - 1):
            x = (1,) + tail
            w = [t * dot(row, x) for t, row in zip(x, a)]
            states[x] = abs(sum(w)) // 2
            if min(w) >= 0 or max(w) <= 0:
                stable[x] = states[x]
        self.assertTrue(0 < len(stable) < len(states))
        top = max(states.values())
        for row in states:
            target = max(energy + abs(dot(row, x)) for x, energy in states.items())
            by_deficit = max(abs(dot(row, x)) - (top - energy)
                             for x, energy in stable.items())
            self.assertEqual(target - top, by_deficit)

    def test_restricted_parent_link(self):
        # The orthogonal projection onto a restricted line may differ from
        # the restriction of the full projection. The needed bound is one-way.
        x = (1, 1, 1, -1, -1, 1)
        y = (-1, 1, -1, 1, 1, -1)
        # The shorter link is supported on the second coordinate. A zero
        # there makes the projection trivial for every live set.
        direction = (2, 1, 1, -1, 0, 1)
        links = [subtract(x, y), subtract(x, tuple(-v for v in y))]
        link = min(links, key=lambda z: sum(t * t for t in project(z, direction)))
        self.assertEqual(link, (0, 2, 0, 0, 0, 0))
        self.assertEqual(project(link, (2, 0, 1, -1, 0, 1)), link)
        full = project(link, direction)
        self.assertEqual(dot(full, full), F(7, 2))
        strict = False
        for count in range(1, len(x) + 1):
            for live in combinations(range(len(x)), count):
                line = tuple(direction[i] for i in live)
                v = tuple(link[i] for i in live)
                left = project(v, line) if any(line) else v
                self.assertLessEqual(dot(left, left), dot(full, full))
                strict |= dot(left, left) < sum(full[i] ** 2 for i in live)
        self.assertTrue(strict)

    def test_level_budget_and_visits(self):
        for n in (1, 13, 256, 997, 10**9 + 7):
            visits = {}
            m = n
            while m:
                h = 1
                while F(n, 4 ** h) > m:
                    h += 1
                d = F(n, 4 ** h)
                self.assertLessEqual(d, m)
                self.assertLessEqual(m, 4 * d)
                # Sum the geometric d_l for l >= h, using sum_s 1/(s+1)^2 <= 2.
                budget = F(2, 64) * d * F(4, 3)
                self.assertLessEqual(budget, F(m, 16))
                for level in range(h, 24):
                    visits[level] = visits.get(level, 0) + 1
                    self.assertLessEqual(visits[level], 2 * level + 1)
                m //= 2

    def test_walk_and_chain_constants(self):
        self.assertEqual(1 - F(1, 4) - F(1, 16) - F(1, 8), F(9, 16))
        self.assertEqual(4 * F(8, 2048), F(1, 8) ** 2)
        for level in range(1, 101):
            self.assertLessEqual(2 * level + 1, 2 * (level + 1))

    def test_window_and_edit_margins(self):
        self.assertGreater(8 / F(22, 7) - F(1, 2), 2)
        self.assertEqual((2 - F(42, 100) * F(14, 3)) / 4, F(1, 100))
        self.assertEqual(F(42, 100) - 2 * F(1, 100), F(40, 100))
        self.assertEqual(F(1, 5) - F(3, 10), -F(1, 10))
        self.assertEqual(F(1, 2) + 2 * F(1, 4), 1)


if __name__ == "__main__":
    main()
