"""Matrix Spencer on the projective encoding misses the conference scale."""
from __future__ import annotations

from minmax_quadratic import (
    matrix_spencer_encoding_radius,
    matrix_spencer_over_sphere,
    spherical_half_bound,
)


def test_encoding_radius_outruns_the_conference_scale():
    orders = (10, 14, 18, 22)
    ratios = [matrix_spencer_over_sphere(n) for n in orders]
    assert all(right > left for left, right in zip(ratios, ratios[1:]))
    assert ratios[-1] > 10.0 * ratios[0]
    assert matrix_spencer_encoding_radius(orders[-1]) > spherical_half_bound(orders[-1])
