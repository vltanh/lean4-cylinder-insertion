"""Add joint cosine bounds for the two outer feet on a split doublet edge."""
from functools import cache
from itertools import combinations
from fractions import Fraction
from math import ceil, factorial


@cache
def weighted_bounds():
    # A degree-16 even Taylor truncation bounds cosine above on [0, pi].
    # Using a lower argument gives another upper bound by monotonicity.
    cosine = []
    for degrees in range(180):
        x = Fraction(degrees * 314159, 180 * 100000)
        value = sum((-1)**k * x**(2*k) / factorial(2*k) for k in range(9))
        cosine.append(ceil(1000000 * value))
    boxes = [(a, b) for a in range(180) for b in range(180)
             if cosine[a] + cosine[b] >= 1530000]
    weights = [(1, 0), (2, 1), (3, 1), (3, 2), (4, 1), (4, 3), (5, 1),
               (5, 2), (5, 3), (1, 1)]
    result = []
    for k, l in weights:
        upper = max(k * (a + 1) + l * (b + 1) for a, b in boxes)
        result.append((k, l, upper))
        if k != l:
            result.append((l, k, upper))
    return result


def split_constraints(shape):
    types, edge_types = shape.split('-')
    edges = list(combinations(range(len(types)), 2))
    if len(edge_types) != len(edges) or any(t not in '0123' for t in types):
        raise ValueError('invalid signed shape')
    first = []
    cursor = 0
    for t in types:
        first.append(cursor)
        cursor += 1 if t == '3' else 2
    result = []
    for e, ((i, j), tag) in enumerate(zip(edges, map(int, edge_types))):
        if tag < 2:
            continue
        if tag > 5:
            raise ValueError('invalid split tag')
        outer = i if tag < 4 else j
        if types[outer] == '3':
            raise ValueError('split outer group must contain two feet')
        s = (1 - 2 * (tag % 2)) * (1 if outer == i else -1)
        p = first[outer]
        for k, l, upper in weighted_bounds():
            term = f'(- (* {k} h{p}_{e}) (* {l} h{p+1}_{e}))'
            if s < 0:
                term = f'(- {term})'
            result.append(f'(assert (>= {term} {90*(k+l)-upper}))')
    return '\n'.join(result)
