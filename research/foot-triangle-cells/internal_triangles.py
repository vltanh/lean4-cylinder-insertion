"""Extend the no-short-foot-triangle clauses to triples containing a parallel pair."""
from fractions import Fraction
from itertools import combinations


def constraints(shape, cutoff):
    from split_graph import sb
    assert sb(17)[0] > cutoff
    count = 0
    internal = {}
    for kind in shape.split('-')[0]:
        if kind == '3':
            count += 1
            continue
        p, q = count, count+1
        count += 2
        gap = f'(- a{p} a{q})'
        # A long internal pair must be more than 73 degrees apart around the
        # transverse unit circle, since cos(73 degrees) exceeds the cutoff.
        internal[p, q] = (f'(and (or (< {gap} (- 73)) (> {gap} 73)) '
                          f'(< {gap} 287) (> {gap} (- 287)))')
    clauses = []
    for triple in combinations(range(count), 3):
        pairs = list(combinations(triple, 2))
        if not any(edge in internal for edge in pairs):
            continue
        possible_long = [internal.get((p,q), f'footlong{p}x{q}') for p,q in pairs]
        clauses.append('(assert (or ' + ' '.join(possible_long) + '))')
    return '\n'.join(clauses)
