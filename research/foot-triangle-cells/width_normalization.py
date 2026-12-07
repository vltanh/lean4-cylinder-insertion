"""Simultaneous width normalization for pairs that straddle no retained group."""
from itertools import combinations

def constraints(shape, center_bounds=False):
    types, digits = shape.split('-')
    outgoing = set()
    for (i, j), digit in zip(combinations(range(len(types)), 2), map(int, digits)):
        role = digit // 2
        if role:
            outgoing.add(i if role == 1 else j)
    result = []
    gap_by_group = {}
    first = 0
    for group, kind in enumerate(types):
        if kind == '3':
            first += 1
            continue
        gap = f'(- a{first+1} a{first})'
        gap_by_group[group] = gap
        if group not in outgoing:
            # With both endpoints carrying identical cross-group signs, name
            # them in increasing azimuth order after perturbing the directions.
            minimum = (45, 99, 152)[int(kind)]
            result.append(f'(assert (or (= {gap} {minimum}) (= {gap} {360-minimum}) '
                          f'(and (>= {gap} 152) (<= {gap} 208))))')
        first += 2
    if center_bounds:
        from fractions import Fraction
        from split_graph import sb
        def at_least(group, width):
            if (45,99,152)[int(types[group])] >= width:
                return 'true'
            gap = gap_by_group[group]
            return (f'(or (and (>= {gap} {width}) (<= {gap} {360-width})) '
                    f'(and (>= {gap} (- {360-width})) (<= {gap} (- {width}))))')
        for (i,j), digit in zip(combinations(range(len(types)),2), digits):
            if digit not in '01' or i not in gap_by_group or j not in gap_by_group:
                continue
            for left in (100,106,112,118,124,130,136,142,148,152,158,164,170,176):
                for right in range(96,180,2):
                    bound = sb(90-Fraction(left,2))[1] + sb(90-Fraction(right,2))[1]
                    if bound < Fraction(7653,10000):
                        for a,b in ((i,j),(j,i)):
                            result.append(f'(assert (not (and {at_least(a,left)} {at_least(b,right)})))')
                        break
    return '\n'.join(result)
