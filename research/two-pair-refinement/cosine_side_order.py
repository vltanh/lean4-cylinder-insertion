"""Compare the sign of a spherical angle with the cosines of its three sides."""

from fractions import Fraction
from functools import cache
from itertools import combinations


@cache
def logarithm_bounds():
    from split_graph import sb

    result = []
    for angle in (15, 30, 45, 60, 75, 85):
        lower, upper = sb(90 - angle)
        low_power = Fraction(1, upper)**16
        high_power = Fraction(1, lower)**16
        low_log = (low_power.numerator // low_power.denominator).bit_length() - 1
        high_log = (high_power.numerator // high_power.denominator).bit_length()
        result.append((angle, low_log, high_log))
    return result


def constraints(shape, word):
    from star import frame

    n = len(shape.split('-')[0])
    _, orders = frame(shape, word)
    clauses = []
    sides = {}
    for i, j in combinations(range(n), 2):
        side, cost = f'side{i}{j}', f'logcos{i}_{j}'
        sides[i, j] = side, cost
        clauses += [f'(declare-fun {cost} () Real)', f'(assert (>= {cost} 0))']
        for cut, lower, upper in logarithm_bounds():
            clauses.append(f'(assert (=> (or (<= {side} {cut}) (>= {side} {180-cut})) (<= {cost} {upper})))')
            clauses.append(f'(assert (=> (and (>= {side} {cut}) (<= {side} {180-cut}) '
                           f'(distinct {side} 90)) (>= {cost} {lower})))')
    for i in range(n):
        for j, k in combinations([v for v in range(n) if v != i], 2):
            a, p = sides[tuple(sorted((i, j)))]
            b, q = sides[tuple(sorted((i, k)))]
            c, h = sides[j, k]
            j_index, j_sign = orders[i][j]
            k_index, k_sign = orders[i][k]
            lo, hi = sorted((j_index, k_index))
            gap = f'(- z{i}_{hi} z{i}_{lo})'
            angle = gap if j_sign == k_sign else f'(- 180 {gap})'
            positive = f'(< {c} 90)'
            product = f'(= (< {a} 90) (< {b} 90))'
            # cos(c) exceeds cos(a)cos(b) precisely when the vertex angle is acute.
            bigger = (f'(ite (= {positive} {product}) (ite {positive} (< {h} (+ {p} {q})) '
                      f'(> {h} (+ {p} {q}))) {positive})')
            smaller = (f'(ite (= {positive} {product}) (ite {positive} (> {h} (+ {p} {q})) '
                       f'(< {h} (+ {p} {q}))) (not {positive}))')
            guard = f'(and (distinct {a} 90) (distinct {b} 90) (distinct {c} 90))'
            clauses.append(f'(assert (=> {guard} (and (= (< {angle} 90) {bigger}) (= (> {angle} 90) {smaller}))))')
            for op in ('<', '>'):
                clauses.append(f'(assert (=> (or (= {a} 90) (= {b} 90)) (= ({op} {angle} 90) ({op} {c} 90))))')
            clauses.append(f'(assert (=> (and (= {c} 90) (distinct {a} 90) (distinct {b} 90)) '
                           f'(= (> {angle} 90) {product})))')
    return '\n'.join(clauses)
