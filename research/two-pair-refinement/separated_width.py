"""Width obstruction for parallel pairs whose projected foot intervals are disjoint."""
from fractions import Fraction
from functools import cache

from check_capacity import sb
from exterior_limit import counts


@cache
def excluded(shape):
    kinds, crossings = shape.split('-')
    if (len(kinds) != 7 or kinds[2:] != '33333' or set(kinds[:2]) - set('012')
            or len(crossings) != 21 or crossings[0] not in '01'):
        return False
    width_floors = []
    for kind, straddled in zip(kinds[:2], counts(shape)[:2]):
        half_width = 76 if kind == '2' else 0
        if straddled >= 5:
            half_width = max(half_width, 68)
        elif straddled >= 4:
            half_width = max(half_width, 62)
        width_floors.append(half_width)
    # For a disjoint pair of intervals, clearance is at most the sum of these cosines.
    upper = sum(sb(90 - h)[1] for h in width_floors)
    return upper < Fraction(7653, 10000)
