"""Necessary rational linear cuts from the spherical sine rule on shared direction pairs."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial



@lru_cache(maxsize=2)
def knots(angles=(5, 12, 20, 30, 42, 54, 66, 78)):
    """Outward integer bounds on -16 log_2(sin(theta)) at first-quadrant knots."""
    bounds = []
    for theta in angles:
        lower_argument = Fraction(theta*314159, 18000000)
        upper_argument = Fraction(theta*314160, 18000000)

        def sine_sum(x, index):
            return sum((-1)**i * x**(2*i+1) / factorial(2*i+1) for i in range(index+1))

        lower_power = sine_sum(lower_argument, 5)**16
        upper_power = sine_sum(upper_argument, 4)**16
        if not 0 < lower_power <= upper_power <= 1:
            raise ValueError("Unexpected first-quadrant sine enclosure")

        lower_log = 0
        while upper_power * 2**(lower_log+1) <= 1:
            lower_log += 1
        upper_log = 0
        while lower_power * 2**upper_log < 1:
            upper_log += 1
        bounds.append((theta, lower_log, upper_log))
    return bounds


def constraints(shape, word):
    """Use the folded ray coordinates of the existing angular model (degrees)."""
    from star import frame
    n = len(shape.split('-')[0])
    _, orders = frame(shape, word)
    assertions = []

    def nonnegative(name):
        assertions.extend([f'(declare-const {name} Real)', f'(assert (>= {name} 0))'])
        return name

    sides = {(i, j): nonnegative(f'mL{i}_{j}') for i, j in combinations(range(n), 2)}
    for triple in combinations(range(n), 3):
        determinant = nonnegative('mD'+'_'.join(map(str,triple)))
        for i in triple:
            j, k = [v for v in triple if v != i]
            a, b = sorted((orders[i][j][0], orders[i][k][0]))
            angle = f'(- z{i}_{b} z{i}_{a})'
            side_j = sides[tuple(sorted((i, j)))]
            side_k = sides[tuple(sorted((i, k)))]
            # -16 log_2(sin(angle)) equals the determinant log minus the two side logs.
            log_sine = f'(- {determinant} {side_j} {side_k})'
            assertions.append(f'(assert (>= {log_sine} 0))')
            for theta, lower, upper in knots():
                inside = f'(and (>= {angle} {theta}) (<= {angle} {180-theta}))'
                assertions.append(f'(assert (=> {inside} (<= {log_sine} {upper})))')
                if lower:
                    outside = f'(or (<= {angle} {theta}) (>= {angle} {180-theta}))'
                    assertions.append(f'(assert (=> {outside} (>= {log_sine} {lower})))')
    return '\n'.join(assertions)
