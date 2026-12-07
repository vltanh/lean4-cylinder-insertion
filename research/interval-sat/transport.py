"""Spherical transport exclusions for full nine-axis products."""

from fractions import Fraction as Q
from itertools import combinations

from interval import enclosure, midpoint_frame
from model import cross, dot, squared_norm


TURN_RATIO = Q(1, 25)
CAP_HEIGHT = (1-TURN_RATIO) / (1+TURN_RATIO)
TRANSPORT_BOUND = Q(137, 200) + 2*TURN_RATIO


def transport_conflict(boxes, threshold, pole):
    """Check a common hemisphere and a 2/25 bound on each holonomy chord."""
    if len(boxes) != 8 or len(pole) != 3 or squared_norm(pole) != 1:
        return False
    if threshold.distance is not None and threshold.distance < TRANSPORT_BOUND:
        return False
    if not threshold.violates(TRANSPORT_BOUND**2, 1) and threshold.distance != TRANSPORT_BOUND:
        return False

    directions = []
    heights = []
    for box in (None,) + boxes:
        direction = enclosure(box)[3:]
        height = dot(pole, direction)
        if height.hi < 0:
            direction = tuple(-value for value in direction)
            height = -height
        if height.lo <= 0:
            return False
        directions.append(direction)
        heights.append(height.lo)
    if min(heights) >= CAP_HEIGHT:
        return True
    for i, j in combinations(range(len(directions)), 2):
        u, v = directions[i], directions[j]
        numerator = dot(pole, cross(u, v))
        denominator = max(0, 1 + dot(u, v).lo) + heights[i] + heights[j]
        if max(abs(numerator.lo), abs(numerator.hi)) > TURN_RATIO * denominator:
            return False
    return True


def suggest_transport(boxes, threshold):
    for box in (None,) + boxes:
        _, pole = midpoint_frame(box)
        if transport_conflict(boxes, threshold, pole):
            return {'transport': [[x.numerator, x.denominator] for x in pole]}
    return None
