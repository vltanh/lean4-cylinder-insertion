"""Rational longitude cutoffs for pairs that could be long in a foot triangle."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

from split_graph import sb
from star import frame


@lru_cache(None)
def longitude_cutoffs(cutoff, step):
    # If |h-k| <= latitude, half the squared chord is controlled by the
    # latitude difference and the angle between the transverse components.
    result = []
    for latitude in range(45, 74, step):
        x = sb(Fraction(latitude, 2))[1] ** 2
        permitted = [
            angle for angle in range(78)
            if x + (1-x) * sb(Fraction(angle, 2))[1] ** 2 < (1-cutoff)/2
        ]
        if permitted:
            result.append((latitude, max(permitted)))
    return result


def constraints(shape, word, cutoff=Fraction(276, 1000), step=2):
    types = shape.split('-')[0]
    n = len(types)
    _, orders = frame(shape, word)
    groups = []
    count = 0
    flags = {}
    clauses = []
    for typ in types:
        size = 1 if typ == '3' else 2
        group = list(range(count, count + size))
        groups.append(group)
        count += size
        if size == 2:
            # A permissive flag suffices for a pair with the same direction.
            flags[tuple(group)] = 'true'

    def positive(i, j, p):
        k, sign = orders[i][j]
        inward = sign * (1 if i < j else -1) < 0
        ray = f'z{i}_{k + (n-1) * inward}'
        foot = f'a{p}'
        return f'(or (and (> {foot} {ray})(< {foot} (+ 180 {ray})))(< {foot} (- {ray} 180)))'

    for e, (i, j) in enumerate(combinations(range(n), 2)):
        for p in groups[i]:
            for q in groups[j]:
                flag = flags[p, q] = f'footlong{p}x{q}'
                clauses.append(f'(declare-const {flag} Bool)')
                gap = f'(- h{p}_{e} h{q}_{e})'
                same = f'(= {positive(i,j,p)} {positive(j,i,q)})'
                side = f'side{i}{j}'
                longitude = f'(ite {same} {side} (- 180 {side}))'
                implications = []
                for latitude, limit in longitude_cutoffs(cutoff, step):
                    small_gap = f'(and (<= {gap} {latitude})(>= {gap} (- {latitude})))'
                    implications.append(f'(or (not {small_gap}) (> {longitude} {limit}))')
                clauses.append(f'(assert (=> {flag} (and ' + ' '.join(implications) + ')))')

    for triple in combinations(range(count), 3):
        condition = [flags[pair] for pair in combinations(triple, 2)]
        if 'true' not in condition:
            clauses.append('(assert (or ' + ' '.join(condition) + '))')
    return '\n'.join(clauses)
