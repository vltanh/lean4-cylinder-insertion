"""Projection bounds for an outside foot on the same side of a pair."""
from fractions import Fraction
from functools import cache
from itertools import combinations


@cache
def lower_height(width):
    from secants import sin_bounds
    from split_graph import sb

    cosine_upper = sb(90 - Fraction(width, 2))[1]
    height = Fraction(7653, 10000) - cosine_upper
    return max(angle for angle in range(-90, 91) if sin_bounds(angle)[1] < height)


def constraints(shape):
    kinds, signs = shape.split('-')
    groups = []
    first = 0
    for kind in kinds:
        count = 1 if kind == '3' else 2
        groups.append(range(first, first + count))
        first += count

    rows = []
    for edge, (i, j) in enumerate(combinations(range(len(kinds)), 2)):
        outer, flip = divmod(int(signs[edge]), 2)
        for pair, outside, side in ((i, j, 1), (j, i, 2)):
            if kinds[pair] == '3' or outer == side:
                continue
            left, right = groups[pair]
            gap = f'(- a{right} a{left})'
            floor = (45, 99, 152)[int(kinds[pair])]
            widths = sorted({floor, 100, 112, 124, 136, 148, 152, 158, 164, 170, 176, 179})
            for width in widths:
                if width < floor:
                    continue
                bound = 'true'
                if width > floor:
                    supplement = 360 - width
                    bound = (f'(or (and (>= {gap} {width}) (<= {gap} {supplement})) '
                             f'(and (>= {gap} (- {supplement})) (<= {gap} (- {width}))))')
                angle = lower_height(width)
                lower = str(angle) if angle >= 0 else f'(- {-angle})'
                for endpoint, foot in enumerate(groups[outside]):
                    sign = (1 - 2*flip) * (1 if outside == i else -1)
                    if outer and endpoint:
                        sign = -sign
                    height = f'h{foot}_{edge}'
                    if sign < 0:
                        height = f'(- {height})'
                    rows.append(f'(assert (=> {bound} (>= {height} {lower})))')
    return '\n'.join(rows)
