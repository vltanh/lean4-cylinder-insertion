"""Strict angle inequalities after the generic rotation of direction groups."""
from itertools import combinations
from star import frame


def strict(shape, determinant_word):
    n = len(shape.split('-')[0])
    width = n - 1
    _, orders = frame(shape, determinant_word)
    assertions = []
    for i in range(n):
        for k in range(width):
            assertions.append(f'(assert (< z{i}_{k} z{i}_{k+1}))')
    for triangle in combinations(range(n), 3):
        angles = []
        for i in triangle:
            j, k = [p for p in triangle if p != i]
            first, last = sorted((orders[i][j][0], orders[i][k][0]))
            angle = f'(- z{i}_{last} z{i}_{first})'
            if orders[i][j][1] != orders[i][k][1]:
                angle = f'(- 180 {angle})'
            angles.append(angle)
        assertions.append('(assert (> (+ ' + ' '.join(angles) + ') 180))')
        for j in range(3):
            a, b, c = angles[j], angles[(j+1) % 3], angles[(j+2) % 3]
            assertions.append(f'(assert (< (- (+ {a} {b}) {c}) 180))')
    return '\n'.join(assertions)
