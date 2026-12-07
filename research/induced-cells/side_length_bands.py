"""Rational bounds joining a spherical side in degrees to its half-angle log."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import ceil, floor

from joined_sides import number
from split_graph import sb


@cache
def knots():
    third = Fraction(1, 3)
    log_lower = 2 * sum(third**(2*j+1) / (2*j+1) for j in range(8))
    # The first omitted denominator bounds all the denominators in the tail.
    log_upper = log_lower + 2 * third**17 / (17 * (1 - third**2))
    pi_lower = Fraction(314159, 100000)
    pi_upper = Fraction(314160, 100000)
    rows = []
    for angle in (0, 20, 40, 60, 75, 85):
        sin_lower, sin_upper = sb(angle)
        cos_lower, cos_upper = sb(90-angle)
        low_power = ((1+sin_lower) / (1-sin_lower))**64
        high_power = ((1+sin_upper) / (1-sin_upper))**64
        low_bit = (low_power.numerator // low_power.denominator).bit_length() - 1
        high_bit = (high_power.numerator // high_power.denominator).bit_length() - 1
        high_bit += high_power != 2**high_bit
        value_lower, value_upper = Fraction(low_bit, 4), Fraction(high_bit, 4)

        derivative_lower = 32*pi_lower / (180*log_upper*cos_upper)
        derivative_upper = 32*pi_upper / (180*log_lower*cos_lower)
        lower = Fraction(floor(1000*derivative_lower), 1000)
        upper = Fraction(ceil(1000*derivative_upper), 1000)
        slope = (lower+upper)/2
        intercept = value_lower - angle*slope - 90*(upper-lower)/2
        rows.append((angle, value_upper, slope, intercept))
    return rows


def constraints(shape, word):
    from side_order import comparisons

    clauses = [comparisons(shape, word)]
    for i, j in combinations(range(len(shape.split('-')[0])), 2):
        half = f'halfSide{i}_{j}'
        side = f'side{i}{j}'
        angle = f'(ite (>= {half} 0) (- 90 {side}) (- {side} 90))'
        magnitude = f'(ite (>= {half} 0) {half} (- {half}))'
        clauses.append(f'(assert (>= {angle} 0))')
        previous = None
        for right, value, slope, intercept in knots():
            tangent = f'(+ {number(intercept)} (* {number(slope)} {angle}))'
            clauses.append(f'(assert (>= {magnitude} {tangent}))')
            if previous is not None:
                left, left_value = previous
                chord_slope = (value-left_value) / (right-left)
                chord_intercept = left_value - left*chord_slope
                chord = f'(+ {number(chord_intercept)} (* {number(chord_slope)} {angle}))'
                interval = f'(and (>= {angle} {left})(<= {angle} {right}))'
                clauses.append(f'(assert (=> {interval} (<= {magnitude} {chord})))')
            previous = right, value
    return '\n'.join(clauses)
