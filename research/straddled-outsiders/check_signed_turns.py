"""Check inclination and width bounds from signed turns of straddled outsiders."""
from bisect import bisect_right
from fractions import Fraction
from functools import cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if not (HERE / 'check_capacity.py').exists():
    sys.path.insert(0, str(HERE.parents[1] / 'work/research/straddled-outsiders'))
from check_capacity import CLEARANCE, SCALE, first_path_widths, sb

GRID = 16
# Inclination, then allowed endpoints of the pivot half-width in sixteenths of a degree.
TELESCOPING_BOUNDS = (
    (0, 1020, 1298), (10, 1029, 1283), (15, 1043, 1261), (20, 1069, 1219),
    (23, 1098, 1177), (24, None, None),
)


@cache
def bearing_slope(inclination, opposite, scale):
    if inclination == 0:
        return scale
    t = Fraction(41)
    factor = sb(90 - inclination)[1]
    if opposite:
        factor /= 1 + sb(inclination)[0]
    sine_upper = sb(t)[1]
    cosine_lower = sb(90 - t)[0]

    def sufficient(numerator):
        angle = t * numerator / scale
        return sb(angle)[0] * cosine_lower >= factor * sine_upper * sb(90 - angle)[1]

    low, high = 0, scale
    assert sufficient(high)
    while low < high:
        middle = (low + high) // 2
        if sufficient(middle):
            high = middle
        else:
            low = middle + 1
    return high


@cache
def sine_bounds(index):
    if index < 0:
        lo, hi = sine_bounds(-index)
        return -hi, -lo
    if index > 90 * GRID:
        return sine_bounds(180 * GRID - index)
    lo, hi = sb(Fraction(index, GRID))
    return (SCALE * lo).__floor__(), (SCALE * hi).__ceil__()


def sine_upper(left, right):
    if left <= 90 * GRID <= right:
        return SCALE
    return max(sine_bounds(left)[1], sine_bounds(right)[1])


def phase_strips(h, sines):
    first = -14 * GRID
    for a in range(-41 * GRID, 41 * GRID):
        forward = sine_upper(h + a, h + a + 2) - CLEARANCE
        backward = sine_upper(h - a - 1, h - a + 1) - CLEARANCE
        if min(forward, backward) < sines[0]:
            continue
        hi = min(-first, first + bisect_right(sines, forward))
        lo = max(first, -first - bisect_right(sines, backward))
        if lo <= hi:
            yield a, lo, hi


def telescoping_widths():
    sines = [sine_bounds(i)[0] for i in range(-14 * GRID, 14 * GRID + 1)]
    assert sines == sorted(sines)
    results = {}
    slopes = {angle: bearing_slope(angle, False, 1000) for angle, _, _ in TELESCOPING_BOUNDS}
    for h in range(90 * GRID):
        strips = list(phase_strips(h, sines))
        if not strips:
            continue
        for angle, slope in slopes.items():
            # Each difference independently chooses its two endpoint strips.
            forward = (max(slope * (a+1) + 1000*hi for a, _, hi in strips)
                       - min(slope*a + 1000*lo for a, lo, _ in strips))
            reverse = (max(slope * (a+1) - 1000*lo for a, lo, _ in strips)
                       - min(slope*a - 1000*hi for a, _, hi in strips))
            if max(forward, reverse) >= 2 * 44980 * GRID:
                results.setdefault(angle, [h, h+1])[1] = h+1
    for angle, low, high in TELESCOPING_BOUNDS:
        actual = tuple(results.get(angle, [None, None]))
        if actual != (low, high):
            raise ValueError(f'Unexpected half-width range {actual} at inclination {angle}')


def alternating_hemispheres():
    # Each step in an alternating sequence is an opposite-hemisphere pair.
    for angle, forbidden in [(65, 2), (20, 3)]:
        scaled_slope = bearing_slope(angle, True, 100)
        _, largest, _ = first_path_widths(scaled_slope)
        if largest >= forbidden:
            raise ValueError(f'Unexpected {forbidden}-outsider path at inclination {angle}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    alternating_hemispheres()
    telescoping_widths()
    print('Verified opposite-hemisphere inclination caps and six signed-turn width bounds.')
