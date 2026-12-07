"""Check how far the intervals spanned by two same-branch sets must overlap."""
from check_capacity import GRID, phase_strips
from block_constraints import BISECTOR_BOUNDS


def first_end_bearings(strips):
    """Lower bounds for the final bearing of paths of each length, in whole grid bins."""
    # Endpoint support values use hundredths of a grid bin.
    gap = 4498 * GRID
    minima = [None] * 4
    ends = [None] * 4
    for a, low, high in strips:
        left, right = 100*a, 100*(a + 1)
        lower, upper = 100*low, 100*high
        for size in (3, 2, 1):
            if size == 1:
                first, last = lower, upper
            else:
                if minima[size-1] is None:
                    continue
                x, y = minima[size-1]
                possibilities = []
                if right + upper >= x + gap:
                    possibilities.append((max(lower, x + gap - right), upper))
                if right - lower >= y + gap:
                    possibilities.append((lower, min(upper, right - y - gap)))
                if not possibilities:
                    continue
                first = min(lo for lo, _ in possibilities)
                last = max(hi for _, hi in possibilities)
            bounds = left + first, left - last
            previous = minima[size]
            minima[size] = bounds if previous is None else (
                min(bounds[0], previous[0]), min(bounds[1], previous[1]))
            if ends[size] is None:
                ends[size] = a
    return ends


def check():
    assert GRID == 8
    margins = {(2, 3): 12, (3, 2): 12, (3, 3): 170}
    first_disjoint_pairs = None
    smallest = {}
    for h in range(90*GRID):
        rows = list(phase_strips(h))
        left = first_end_bearings(rows)
        # Reversing the bearing coordinate preserves absolute phase differences.
        right = first_end_bearings([(-a-1, lo, hi) for a, lo, hi in reversed(rows)])
        if left[2] is not None and right[2] is not None and left[2] + right[2] <= 0:
            if first_disjoint_pairs is None:
                first_disjoint_pairs = h
        for row in BISECTOR_BOUNDS:
            if 2*h >= row[0]*GRID:
                continue
            for size in (2, 3):
                required = row[size-1]
                if required is None:
                    continue
                for reaches in (left, right):
                    if reaches[size] is not None and reaches[size] < required:
                        raise ValueError(f'Insufficient bisector reach in width bin {h}')
        for (i, j), required in margins.items():
            if left[i] is None or right[j] is None:
                continue
            overlap = left[i] + right[j]
            if overlap < required:
                raise ValueError(f'Overlap too small for {i} and {j} in half-width bin {h}')
            smallest[i, j] = min(smallest.get((i, j), overlap), overlap)
    if first_disjoint_pairs != 467 or smallest != margins:
        raise ValueError(f'Unexpected bounds: {first_disjoint_pairs}, {smallest}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    check()
    print('Verified 116.75° for two separated pairs and overlaps of 1.5° and 21.25°.')
