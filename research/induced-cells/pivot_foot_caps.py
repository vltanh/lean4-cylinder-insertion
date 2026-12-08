"""Count outside feet in the two spherical caps of a wide parallel pair."""
from fractions import Fraction
from functools import cache
from itertools import combinations

from split_graph import sb


@cache
def check_thresholds():
    clearance = Fraction(7653, 10000)
    assert 2*sb(22)[1] < clearance
    assert clearance + sb(14)[0] > 1
    assert (clearance + sb(Fraction(19, 2))[0])**2 > 1 - clearance**2/4
    assert clearance - sb(Fraction(15, 2))[1] > Fraction(12663, 20105)
    assert clearance - sb(Fraction(3, 10))[1] > Fraction(19, 25)


def constraints(shape):
    check_thresholds()
    kinds, tags = shape.split('-')
    groups = []
    next_foot = 0
    for kind in kinds:
        size = 1 if kind == '3' else 2
        groups.append(range(next_foot, next_foot + size))
        next_foot += size
    edges = list(combinations(range(len(kinds)), 2))
    clauses = []
    for pivot, members in enumerate(groups):
        if len(members) == 1:
            continue
        p, q = members
        difference = f'(- a{p} a{q})'
        magnitude = f'(ite (>= {difference} 0) {difference} (- {difference}))'
        width = f'fcw{pivot}'
        clauses.append(f'(define-fun {width} () Real '
                       f'(ite (<= {magnitude} 180) {magnitude} (- 360 {magnitude})))')

        fronts = []
        for edge, ((i,j), tag) in enumerate(zip(edges, map(int, tags))):
            if pivot not in (i,j) or tag//2 == (1 if pivot == i else 2):
                continue
            other = j if pivot == i else i
            sign = 1 - 2*(tag % 2)
            if pivot == i:
                sign = -sign
            height = f'(+ h{p}_{edge} h{q}_{edge})'
            for index in range(len(groups[other])):
                # A pair straddling the pivot places its two feet on opposite sides.
                outward = -sign if index and tag//2 else sign
                front = f'fc{pivot}_{other}_{index}'
                relation = '<' if outward < 0 else '>'
                clauses.append(f'(define-fun {front} () Bool ({relation} {height} 0))')
                fronts.append(front)

        # Forbidden occupation, cap side, and width interval in degrees.
        limits = ((3,True,'136','180'), (2,True,'136','161'), (1,True,'136','152'),
                  (4,False,'165','180'), (3,False,'(/ 897 5)','180'))
        for count, front, lo, hi in limits:
            guard = f'(and (>= {width} {lo})(<= {width} {hi})(< {width} 180))'
            for subset in sorted(tuple(sorted(row)) for row in combinations(fronts, count)):
                tests = [v if front else f'(not {v})' for v in subset]
                clauses.append(f'(assert (not (and {guard} {" ".join(tests)})))')
        if len(fronts) > 4:
            clauses.append(f'(assert (< {width} 180))')
    return '\n'.join(clauses)
