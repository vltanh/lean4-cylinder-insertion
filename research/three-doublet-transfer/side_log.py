"""Tie angular side distances to log sine distances on shared direction pairs."""
from itertools import combinations
from sine_metric import knots


def links(shape, word):
    n = len(shape.split('-')[0])
    assertions = []
    for i, j in combinations(range(n), 2):
        phi, weight = f'side{i}{j}', f'mL{i}_{j}'
        for t,lo,hi in knots():
            assertions.append(f'(assert (=> (and (>= {phi} {t}) (<= {phi} {180-t})) (<= {weight} {hi})))')
            if lo:
                assertions.append(f'(assert (=> (or (<= {phi} {t}) (>= {phi} {180-t})) (>= {weight} {lo})))')
    return '\n'.join(assertions)
