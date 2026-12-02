"""The proved step ceiling does not force the all-future comparison."""
from __future__ import annotations

import math

from minmax_quadratic import step_ceiling_alpha_modulus


def test_sqrt_window_modulus_exceeds_the_sandwich_diameter():
    orders = (36, 100, 256, 1024, 4096)
    diameter = 0.5 - 1.0 / math.pi
    values = [step_ceiling_alpha_modulus(n, int(math.sqrt(n))) for n in orders]
    assert all(right > left for left, right in zip(values, values[1:]))
    assert values[-1] > 0.9
    assert all(value > diameter for value in values)


def test_full_doubling_window_grows():
    orders = (36, 100, 256, 1024)
    values = [step_ceiling_alpha_modulus(n, n) for n in orders]
    assert all(right > left for left, right in zip(values, values[1:]))
    assert values[-1] > 2.0 * values[0]
