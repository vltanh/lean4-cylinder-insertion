"""Count outsiders lying outside the projections of a wide parallel pair."""
from bisect import bisect_right
from functools import cache
from itertools import combinations, product
from pathlib import Path
import sys

from check_signed_turns import CLEARANCE, GRID, SCALE, sine_bounds
HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
sys.path.insert(0, str(RESEARCH/'three-doublets'))
from z3replay import solve

# Upper bounds on weighted sums of absolute bearing and phase.
WEIGHTS = ((1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (4, 1), (5, 1),
           (6, 1), (8, 1), (12, 1), (20, 1), (3, 2), (4, 3), (5, 2), (7, 2))
# Minimum effective branch width in sixteenths of a degree, and forbidden count.
FORBIDDEN = ((1590, 2), (1495, 3), (1436, 4), (1322, 5), (1298, 6), (1258, 7))


@cache
def corners(width):
    # -cos is increasing on the phase interval [0,90].
    phase_keys = [-sine_bounds(90*GRID-i)[1] for i in range(90*GRID+1)]
    assert phase_keys == sorted(phase_keys)
    result = []
    for a in range(41*GRID):
        projection = CLEARANCE - sine_bounds(90*GRID-width-a)[1]
        if projection > SCALE:
            continue
        upper = min(90*GRID, bisect_right(phase_keys, -projection))
        result.append((a+1, upper))
    return result


def count(width, size):
    points = corners(width)
    if not points:
        return
    clauses = ['(set-logic QF_LRA)']
    for i in range(size):
        clauses.extend((f'(declare-const x{i} Real)', f'(declare-const y{i} Real)'))
    for bearing, phase in WEIGHTS:
        limit = max(bearing*a + phase*p for a, p in points)
        for s, t in product((-1, 1), repeat=2):
            x = GRID*(s*bearing+t*phase)
            y = GRID*(s*bearing-t*phase)
            for i in range(size):
                clauses.append(f'(assert (<= (+ (* {x} x{i}) (* {y} y{i})) {2*limit}))')
    for i, j in combinations(range(size), 2):
        x = f'(- x{j} x{i})'
        y = f'(- y{j} y{i})'
        clauses.append(f'(assert (>= {x} 0))')
        clauses.append(f'(assert (or (> (* 100 {x}) 4498) (> (* 100 {y}) 4498) (< (* 100 {y}) (- 4498))))')
    clauses.append('(check-sat)')
    if solve('\n'.join(clauses)) != 'unsat':
        raise ValueError(f'{size} outsiders survived at width {width}/{GRID}')


def check():
    assert GRID == 16
    # No homogeneous bearing has magnitude 41 degrees or larger.
    assert sine_bounds(76*GRID)[0]*sine_bounds(41*GRID)[0] > (
        SCALE*(SCALE-CLEARANCE+sine_bounds(14*GRID)[1]))
    for width, size in FORBIDDEN:
        count(width, size)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    check()
    print('Verified all six homogeneous-outsider branch capacities for wide parallel pairs.')
