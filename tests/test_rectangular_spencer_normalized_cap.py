"""Rectangular Matrix Spencer shape stays above the conference cap."""
from __future__ import annotations

import math

from minmax_quadratic import rectangular_spencer_normalized_cap


def test_rectangular_spencer_cap_stays_above_one_half():
    orders = (32, 64, 128, 256, 512, 1024, 2048, 4096)
    caps = [rectangular_spencer_normalized_cap(n) for n in orders]
    limit = math.sqrt(math.log(2.0) / 2.0)
    chernoff = math.sqrt(math.log(2.0))
    assert all(right > left for left, right in zip(caps, caps[1:]))
    assert all(cap > 0.5 for cap in caps)
    assert all(cap < limit < chernoff for cap in caps)
    assert limit - caps[-1] < caps[-1] - 0.5
