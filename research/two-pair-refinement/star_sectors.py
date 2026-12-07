"""Bounds on the shared incident-ray gaps after choosing sectors for all feet at a pivot."""

from itertools import permutations
from star import frame, local


def difference_bound(pivot, left, right, upper):
    limit = str(upper) if upper >= 0 else f'(- {-upper})'
    return f'(<= (- z{pivot}_{right} z{pivot}_{left}) {limit})'


def constraints(shape, word):
    keys, _ = frame(shape, word)
    width = len(keys) - 1
    pairs = list(permutations(range(width), 2))
    clauses = []
    for pivot, key in enumerate(keys):
        sectors = local(key)
        if not sectors:
            return '(assert false)'
        bounds = [max(matrix[left * width + right] for matrix in sectors)
                  for left, right in pairs]
        for (left, right), upper in zip(pairs, bounds):
            if upper < (180 if left < right else 0):
                clauses.append('(assert ' + difference_bound(pivot, left, right, upper) + ')')
        if len(sectors) == 1:
            continue
        alternatives = []
        for matrix in sectors:
            conditions = [difference_bound(pivot, left, right, matrix[left * width + right])
                          for (left, right), upper in zip(pairs, bounds)
                          if matrix[left * width + right] < upper]
            if not conditions:
                break
            alternatives.append('(and ' + ' '.join(conditions) + ')')
        else:
            clauses.append('(assert (or ' + ' '.join(alternatives) + '))')
    return '\n'.join(clauses)
