"""Equatorial replacement bounds for the outstanding normalized 487 group."""
from fractions import Fraction
from functools import cache


@cache
def equality_knots(start=-12, step=4):
    from split_graph import sb

    def sine(x):
        if x >= 0:
            return sb(x)
        lower, upper = sb(-x)
        return -upper, -lower

    result = []
    for a in range(start, 91, step):
        values = [b for b in range(-90, 91)
                  if sine(a)[0] - sine(b)[1] > Fraction(766, 1000)]
        if values:
            result.append((a, max(values)))
    return result


def constraints(shape, word, tight=False):
    if shape != '012333-000002003232110':
        raise ValueError('These constraints require the segregated first doublet of shape 487')
    from enhanced import WEIGHTS
    from parallel_bisectors import feet_by_group, number, scalar
    from star import frame
    from split_graph import sb

    lower = Fraction(7653, 10000)
    upper = Fraction(766, 1000)
    assert (2-upper**2)**2 < 2 < (2-lower**2)**2
    assert 1-lower < sb(14)[0] and Fraction(1,2) + sb(14)[1] < lower

    _, orders = frame(shape, word)
    groups = feet_by_group(shape.split('-')[0])
    lines = ['(assert (or (= (- a1 a0) 45) (= (- a0 a1) 315)))']
    left, right = {}, {}
    margin = '(/ 1 1000)' if tight else '1'
    minimum_end = '(/ 44999 1000)' if tight else '44'
    maximum_length = '(/ 90001 1000)' if tight else '91'
    for j, group in enumerate(groups[1:], 1):
        edge = j-1
        ray, orientation = orders[0][j]
        base = f'z0_{ray + (5 if orientation < 0 else 0)}'
        center = f'capM{j}'
        lines.append(f'(declare-const {center} Real)')
        lines.append(f'(assert (or (= {center} {base})(= {center} (+ 360 {base}))'
                     f'(= {center} (- {base} 360))))')
        for p in group:
            width = f'capB{p}'
            outside = f'h{p}_{edge}'
            boundary = f'(- 90 {width})'
            lines.append(f'(declare-const {width} Real)')
            lines.append(f'(assert (and (>= {width} 0)(<= {width} 104)))')
            for k, l, limit in WEIGHTS:
                lines.append(f'(assert (>= (- (* {k} {boundary}) (* {l} {outside})) '
                             f'{number(90*(k+l)-limit)}))')
            for a, b in equality_knots():
                lines.append(f'(assert (or (< {boundary} {number(a)})(> {outside} {number(b)})))')
            left[p] = scalar(lines, f'capL{p}', f'(- {center} {width})')
            right[p] = scalar(lines, f'capR{p}', f'(+ {center} {width})')
            lines.append(f'(assert (and (< {left[p]} (+ a0 {margin}))(> {right[p]} (+ a0 {minimum_end}))))')

    lines.append('(assert (or ' + ' '.join(f'(>= {value} (- a0 {margin}))' for value in left.values()) + '))')
    for removed in left:
        witnesses = [f'(< (- {right[j]} {left[k]}) {maximum_length})'
                     for j in left if j != removed for k in left if k != removed]
        lines.append('(assert (or ' + ' '.join(witnesses) + '))')
    if tight:
        for a, b in equality_knots(-13, 2):
            for j, group in enumerate(groups[1:], 1):
                for p in group:
                    lines.append(f'(assert (or (< (- 90 capB{p}) {number(a)})(> h{p}_{j-1} {number(b)})))')
    return '\n'.join(lines)
