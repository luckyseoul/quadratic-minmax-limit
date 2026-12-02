"""The exact reverse-information identity carries a growing alpha slack."""
from __future__ import annotations

import math

from minmax_quadratic import bsc_reverse_normalized_slack


def test_synchronized_slack_grows_past_the_sandwich():
    orders = (32, 128, 512, 2048)
    diameter = 0.5 - 1.0 / math.pi
    values = [bsc_reverse_normalized_slack(n, 2, 1.0) for n in orders]
    assert all(right > left for left, right in zip(values, values[1:]))
    assert values[-1] > 2.0 * values[0]
    assert all(value > diameter for value in values)
