"""Check lower bounds on the bearing span of two or three same-branch outsiders."""
from bisect import bisect_right
from itertools import accumulate

from check_capacity import GRID, phase_strips
from span_constraints import SPAN_BOUNDS


def threshold_table(points, extremum):
    ordered = sorted(points)
    keys = [key for key, _ in ordered]
    values = list(accumulate((value for _, value in ordered), extremum))
    return keys, values


def eligible(table, threshold):
    keys, values = table
    position = bisect_right(keys, threshold)
    return values[position-1] if position else None


def lower_spans(strips):
    # Bounds in hundredths of one bearing bin.
    required = 4498 * GRID
    pair = triple = None

    def lower(current, value):
        return value if current is None else min(current, value)

    for sign in (1, -1):
        # Reflecting all phase signs preserves the pairwise transport test.
        rows = [(100*a, 100*(a+1),
                 100*(lo if sign > 0 else -hi), 100*(hi if sign > 0 else -lo))
                for a, lo, hi in strips]
        before = threshold_table(((left + low, right) for left, right, low, _ in rows), max)
        after = threshold_table(((low - right, left) for left, right, low, _ in rows), min)
        for left, right, _, high in rows:
            start = eligible(before, right + high - required)
            if start is not None:
                pair = lower(pair, left - start)
            # A local maximum of the reflected phase allows a left step in
            # alpha+phi and a right step in alpha-phi.
            end = eligible(after, high - left - required)
            if start is not None and end is not None:
                triple = lower(triple, end - start)
            # For monotone phases, the two consecutive inequalities telescope.
            start = eligible(before, right + high - 2*required)
            if start is not None:
                triple = lower(triple, left - start)
    return pair, triple


def check():
    assert GRID == 8
    for h in range(90*GRID):
        pair, triple = lower_spans(list(phase_strips(h)))
        for width, two, three in SPAN_BOUNDS:
            if 2*h < width*GRID:
                if pair is not None and pair < 100*two:
                    raise ValueError(f'Two-point span too small in width bin {h}')
                if triple is not None and triple < 100*three:
                    raise ValueError(f'Three-point span too small in width bin {h}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    check()
    print(f'Verified same-branch bearing spans at {len(SPAN_BOUNDS)} pivot widths.')
