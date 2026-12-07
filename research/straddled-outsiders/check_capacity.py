"""Check the meridional angular bound and count possible same-branch outsiders."""
from bisect import bisect_right
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'reflected-doublet-cells'))
from split_graph import sb

GRID = 8              # angular bin endpoints in eighths of a degree
SCALE = 10**8         # fixed-point scale for sine inequalities
CLEARANCE = 7653 * 10**4


@lru_cache(None)
def sine_bounds(index):
    if index < 0:
        lower, upper = sine_bounds(-index)
        return -upper, -lower
    if index > 90 * GRID:
        return sine_bounds(180 * GRID - index)
    lower, upper = sb(Fraction(index, GRID))
    return (lower * SCALE).__floor__(), (upper * SCALE).__ceil__()


def sine_upper(left, right):
    if left <= 90 * GRID <= right:
        return SCALE
    return max(sine_bounds(left)[1], sine_bounds(right)[1])


@lru_cache(None)
def phase_sines():
    values = tuple(sine_bounds(j)[0] for j in range(-14 * GRID, 14 * GRID + 1))
    assert values == tuple(sorted(values))
    return values


def phase_strips(h):
    """Yield the bearing bin and the two outward phase endpoints for width bin h."""
    phase_min, phase_max = -14 * GRID, 14 * GRID
    sines = phase_sines()
    for a in range(-41 * GRID, 41 * GRID):
        plus = sine_upper(h + a, h + a + 2) - CLEARANCE
        minus = sine_upper(h - a - 1, h - a + 1) - CLEARANCE
        if min(plus, minus) < sines[0]:
            continue
        high = min(phase_max, phase_min + bisect_right(sines, plus))
        low = max(phase_min, -phase_min - bisect_right(sines, minus))
        if low > high:
            continue
        yield a, low, high


def first_path_widths(bearing_scale):
    """Track the first possible half-width bin for each same-branch path length."""
    strips, longest = 0, 0
    first_width = {}
    for h in range(90 * GRID):
        # Minima of alpha+phi and alpha-phi at the ends of shorter paths.
        # All path arithmetic uses hundredths of an angular bin.
        best_x = [None] * 5
        best_y = [None] * 5
        for a, low, high in phase_strips(h):
            strips += 1
            left, right = bearing_scale * a, bearing_scale * (a + 1)
            lower, upper = 100 * low, 100 * high
            gap = 4498 * GRID
            for length in range(4, 0, -1):
                if length == 1:
                    first, last = lower, upper
                else:
                    x, y = best_x[length - 1], best_y[length - 1]
                    if x is None:
                        continue
                    intervals = []
                    if right + upper >= x + gap:
                        intervals.append((max(lower, x + gap - right), upper))
                    if right - lower >= y + gap:
                        intervals.append((lower, min(upper, right - y - gap)))
                    if not intervals:
                        continue
                    first = min(row[0] for row in intervals)
                    last = max(row[1] for row in intervals)
                min_x, min_y = left + first, left - last
                if best_x[length] is None or min_x < best_x[length]:
                    best_x[length] = min_x
                if best_y[length] is None or min_y < best_y[length]:
                    best_y[length] = min_y
                longest = max(longest, length)
                first_width.setdefault(length, h)
            if best_x[4] is not None:
                raise ValueError(f'Four-point path survived width bin {h} and bearing bin {a}')
    return strips, longest, first_width


def check():
    assert 2 * sb(Fraction(2249, 100))[1] < Fraction(7653, 10000)
    assert sine_bounds(49 * GRID)[1] < CLEARANCE
    assert sine_bounds(14 * GRID)[0] > SCALE - CLEARANCE
    strips, longest, first_width = first_path_widths(100)
    if first_width.get(2) != 414 or first_width.get(3) != 506:
        raise ValueError(f'Unexpected first half-width bins: {first_width}')
    return strips, longest


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    strips, longest = check()
    print(f'Checked {strips} closed strips. Maximum same-branch path length: {longest}.')
