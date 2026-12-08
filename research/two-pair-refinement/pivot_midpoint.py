"""Relate each incident normal to the midpoint and chord of its parallel pair."""

from fractions import Fraction
from functools import cache
from itertools import combinations


@cache
def straddled_limits():
    from split_graph import sb

    clearance = Fraction(7653, 10000)
    limits = []
    for half_width in (50, 54, 60, 66, 72, 76, 80, 83, 86, 90):
        sine = sb(half_width)[1]
        # A straddled normal makes an acute angle a to the chord with
        # sin(h) cos(a) >= clearance.
        cut = next(a for a in range(91) if sine * sb(90 - a)[1] < clearance)
        limits.append((2 * half_width, 180 - 2 * cut))
    return limits


def constraints(shape, word):
    from star import frame

    kinds, codes = shape.split('-')
    edges = list(combinations(range(len(kinds)), 2))
    _, orders = frame(shape, word)
    clauses = []
    first = 0
    for pivot, kind in enumerate(kinds):
        size = 1 + (kind != '3')
        p, q = first, first + 1
        first += size
        if size == 1:
            continue
        rays = []
        for (i, j), code in zip(edges, map(int, codes)):
            if pivot in (i, j):
                other = j if i == pivot else i
                straddled = code // 2 == (1 if i == pivot else 2)
                rays.append((other, straddled))
        if not any(straddled for _, straddled in rays):
            continue
        for other, straddled in rays:
            rank = orders[pivot][other][0]
            shift = f'midShift{pivot}_{other}'
            separation = f'midSep{pivot}_{other}'
            raw = f'(- (+ a{p} a{q}) (* 2 z{pivot}_{rank}))'
            clauses.append(f'(define-fun {shift} () Real {raw})')
            # The pair midpoint is defined modulo 180 degrees. Doubling
            # the signed difference puts it in [-360,720].
            def magnitude(x):
                return f'(ite (>= {x} 0) {x} (- {x}))'
            adjusted = magnitude(f'(- {shift} 360)')
            folded = (f'(ite (<= {shift} (- 180)) (+ 360 {shift}) '
                      f'(ite (<= {shift} 180) {magnitude(shift)} '
                      f'(ite (<= {shift} 540) {adjusted} (- 720 {shift}))))')
            clauses.append(f'(define-fun {separation} () Real {folded})')
            if straddled:
                for width, lower in straddled_limits():
                    clauses.append(f'(assert (=> (<= ow{pivot} {width}) (> {separation} {lower})))')
            else:
                # Twice the exterior deviation b satisfies 2b + 2h < 207.2.
                clauses.append(f'(assert (< (+ {separation} ow{pivot}) (/ 1036 5)))')
    return '\n'.join(clauses)
