"""Simultaneous width normalization for pairs that straddle no retained group."""
from itertools import combinations

def constraints(shape):
    types, digits = shape.split('-')
    outgoing = set()
    for (i, j), digit in zip(combinations(range(len(types)), 2), map(int, digits)):
        role = digit // 2
        if role:
            outgoing.add(i if role == 1 else j)
    result = []
    first = 0
    for group, kind in enumerate(types):
        if kind == '3':
            first += 1
            continue
        if group not in outgoing:
            # With both endpoints carrying identical cross-group signs, name
            # them in increasing azimuth order after perturbing the directions.
            minimum = (45, 99, 152)[int(kind)]
            gap = f'(- a{first+1} a{first})'
            result.append(f'(assert (or (= {gap} {minimum}) (= {gap} {360-minimum}) '
                          f'(and (>= {gap} 152) (<= {gap} 208))))')
        first += 2
    return '\n'.join(result)
