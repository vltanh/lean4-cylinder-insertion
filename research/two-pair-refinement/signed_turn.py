"""Signed meridional transport of two tangent feet straddled by one pair."""
from fractions import Fraction
from itertools import combinations
from split_graph import sb
from star import frame


def constraints(shape, word, *, reflected=False, split_branches=False):
    if reflected and 2 * sb(22)[1] >= Fraction(3, 4):
        raise ValueError('Reflected chord cutoff is too large')
    kinds, tags = shape.split('-')
    count = len(kinds)
    edges = {pair: i for i, pair in enumerate(combinations(range(count), 2))}
    triples = sorted(combinations(range(count), 3), key=lambda t: sum(1 << i for i in t))
    _, orders = frame(shape, word)
    groups = []
    first = 0
    for kind in kinds:
        size = 1 if kind == '3' else 2
        groups.append(range(first, first + size))
        first += size

    def signed(value, negative):
        return f'(- {value})' if negative else value

    def angle(vertex, left, right, orientation):
        a, first_sign = orders[vertex][left]
        b, second_sign = orders[vertex][right]
        lo, hi = sorted((a, b))
        gap = f'(- z{vertex}_{hi} z{vertex}_{lo})'
        return gap if first_sign * second_sign * orientation > 0 else f'(- 180 {gap})'

    clauses = []
    for pivot, group in enumerate(groups):
        if len(group) != 2:
            continue
        outsiders = []
        for j, feet in enumerate(groups):
            if j == pivot:
                continue
            edge = edges[tuple(sorted((pivot, j)))]
            role, bit = divmod(int(tags[edge]), 2)
            if role != (1 if pivot < j else 2):
                continue
            orientation = 1 - 2*bit
            outward = orientation * (1 if pivot < j else -1)
            for foot in feet:
                phase = signed(f'h{foot}_{edge}', outward < 0)
                branch = f'merBranch{pivot}_{foot}'
                outsiders.append((j, orientation, foot, phase, branch))

        for left, right in combinations(outsiders, 2):
            j, left_orientation, p, x, branch_p = left
            k, right_orientation, q, y, branch_q = right
            if j == k:
                if not split_branches:
                    continue
                turn = '0'
            else:
                indices = (pivot, j, k)
                triple = triples.index(tuple(sorted(indices)))
                parity = sum(a > b for a, b in combinations(indices, 2))
                negative = ((word >> triple) & 1) ^ (parity & 1) ^ (left_orientation != right_orientation)
                at_j = angle(j, pivot, k, right_orientation)
                at_k = angle(k, pivot, j, left_orientation)
                turn = signed(f'(- 180 {at_j} {at_k})', negative)

            if split_branches:
                name = f'turn{pivot}_{p}_{q}'
                clauses.append(f'(define-fun {name} () Real {turn})')
                for negative, choice in ((True, branch_p), (False, f'(not {branch_p})')):
                    phase = f'(+ {name} {signed(f"(- {y} {x})", negative)})'
                    guard = f'(and (= {branch_p} {branch_q}) {choice})'
                    clauses.append(f'(assert (=> {guard} (or (> {phase} (/ 2249 50)) (< {phase} (- (/ 2249 50))))))')
                continue

            # merBranch is true precisely for the negative meridional branch.
            for inverse in range(1 + int(reflected)):
                difference = f'(+ {x} {y})' if inverse else f'(- {x} {y})'
                travel = f'(+ {turn} (ite {branch_p} {difference} (- {difference})))'
                cutoff = '44' if inverse else '(/ 2249 50)'
                if inverse:
                    guard = f'(and (not (= {branch_p} {branch_q})) (not rf{min(p,q)}_{max(p,q)}))'
                else:
                    guard = f'(= {branch_p} {branch_q})'
                clauses.append(f'(assert (=> {guard} (or (> {travel} {cutoff}) (< {travel} (- {cutoff})))))')
    return '\n'.join(clauses)
