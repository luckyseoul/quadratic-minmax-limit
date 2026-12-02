"""The cube fourth moment cannot pin alpha_n to the conference scale."""
from __future__ import annotations

import math

from minmax_quadratic import fourth_moment_normalized_cap


def test_cap_vanishes_inside_the_sandwich():
    orders = (64, 256, 1024, 4096)
    values = [fourth_moment_normalized_cap(n) for n in orders]
    diameter = 0.5 - 1.0 / math.pi
    assert all(right < left for left, right in zip(values, values[1:]))
    assert values[-1] < values[0] / 5.0
    assert all(value < diameter for value in values)
