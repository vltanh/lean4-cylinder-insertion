"""Convex bounds coupling the sine and half-angle of every spherical side."""
from fractions import Fraction
from functools import cache
from itertools import combinations


def number(value):
    value = Fraction(value)
    magnitude = str(abs(value.numerator))
    if value.denominator != 1:
        magnitude = f'(/ {magnitude} {value.denominator})'
    return magnitude if value >= 0 else f'(- {magnitude})'


@cache
def log_bounds(k, units=1):
    """Enclose 16 log2(1 + 2^-k) on a grid with step 1/units."""
    power = Fraction(2**k + 1, 2**k)**(16*units)
    lower = 0
    while 2**(lower + 1) <= power:
        lower += 1
    upper = lower if power == 2**lower else lower + 1
    return Fraction(lower, units), Fraction(upper, units)


def constraints(shape):
    group_count = len(shape.split('-')[0])
    clauses = []
    for i, j in combinations(range(group_count), 2):
        half = f'halfSide{i}_{j}'
        sine = f'mL{i}_{j}'
        absolute = f'(ite (>= {half} 0) {half} (- {half}))'
        for k in (1, 2, 3, 5):
            lower, _ = log_bounds(k)
            slope = Fraction(2**k - 1, 2 * (2**k + 1))
            intercept = 8*k - 16 + lower - 16*k*slope
            # Both tangents remain valid by evenness of the side function.
            for sign in (1, -1):
                tangent = f'(+ {number(intercept)} (* {number(sign*slope)} {half}))'
                clauses.append(f'(assert (<= {tangent} {sine}))')
        clauses.append(f'(assert (<= (* 2 {sine}) {absolute}))')
        for k in (1, 2, 3):
            _, upper = log_bounds(k)
            cap = f'(+ {absolute} {number(-32 + 2*upper)})'
            clauses.append(f'(assert (=> (>= {absolute} {16*k}) (<= (* 2 {sine}) {cap})))')
    return '\n'.join(clauses)


def bands(shape):
    """Use upper chords and lower tangents on a finer grid for the same side."""
    group_count = len(shape.split('-')[0])
    clauses = []
    for i, j in combinations(range(group_count), 2):
        half = f'halfSide{i}_{j}'
        sine = f'mL{i}_{j}'
        absolute = f'(ite (>= {half} 0) {half} (- {half}))'
        left, previous_upper = 0, 0
        for k in (1, 2, 3, 4, 6, 8):
            right = 16*k
            correction_lower, correction_upper = log_bounds(k, units=8)
            lower = 8*k - 16 + correction_lower
            upper = 8*k - 16 + correction_upper
            tangent_slope = Fraction(2**k - 1, 2*(2**k + 1))
            tangent_intercept = lower - right*tangent_slope
            for sign in (1, -1):
                tangent = f'(+ {number(tangent_intercept)} (* {number(sign*tangent_slope)} {half}))'
                clauses.append(f'(assert (>= {sine} {tangent}))')
            chord_slope = (upper - previous_upper)/(right - left)
            chord_intercept = previous_upper - left*chord_slope
            chord = f'(+ {number(chord_intercept)} (* {number(chord_slope)} {absolute}))'
            interval = f'(and (>= {absolute} {left})(<= {absolute} {right}))'
            clauses.append(f'(assert (=> {interval} (<= {sine} {chord})))')
            left, previous_upper = right, upper
    return '\n'.join(clauses)


def polar_volume(shape):
    """Relate the triple determinant to the determinant of its unit edge normals."""
    clauses = []
    for i, j, k in combinations(range(len(shape.split('-')[0])), 3):
        triple = f'{i}_{j}_{k}'
        determinant = f'mD{triple}'
        sides = f'(+ mL{i}_{j} mL{i}_{k} mL{j}_{k})'
        slack_logs = ' '.join(f'halfLog{triple}_{a}' for a in range(4))
        clauses.append(f'(assert (= (+ (* 4 {determinant}) 32) (+ (* 2 {sides}) {slack_logs})))')
    return '\n'.join(clauses)
