"""Necessary side and angle comparisons for nondegenerate spherical triangles."""
from itertools import combinations

from star import frame


def comparisons(shape, word):
    n = len(shape.split('-')[0])
    _, orders = frame(shape, word)
    clauses = []

    def supplement(value):
        return f'(- 180 {value})'

    for a, b in combinations(range(n), 2):
        side = f'side{a}{b}'
        clauses.append(f'(declare-const {side} Real)')
        clauses.append(f'(assert (and (< 0 {side}) (< {side} 180)))')

    for triple in combinations(range(n), 3):
        angles, sides = [], []
        for vertex in triple:
            a, b = [i for i in triple if i != vertex]
            first, sign_a = orders[vertex][a]
            last, sign_b = orders[vertex][b]
            lo, hi = sorted((first, last))
            folded = f'(- z{vertex}_{hi} z{vertex}_{lo})'
            angles.append(folded if sign_a == sign_b else supplement(folded))
            sides.append(f'side{a}{b}')
        clauses.append('(assert (< (+ ' + ' '.join(sides) + ') 360))')
        for j in range(3):
            a, b, c = sides[j], sides[(j+1) % 3], sides[(j+2) % 3]
            clauses.append(f'(assert (< {a} (+ {b} {c})))')
        for a, b in combinations(range(3), 2):
            for flip in (False, True):
                angle_b = supplement(angles[b]) if flip else angles[b]
                side_b = supplement(sides[b]) if flip else sides[b]
                for op in ('<', '>'):
                    clauses.append(f'(assert (= ({op} {angles[a]} {angle_b}) '
                                   f'({op} {sides[a]} {side_b})))')
    return '\n'.join(clauses)
