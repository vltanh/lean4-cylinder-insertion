"""Spherical triangle inequalities for the common distances between tangency feet."""
from fractions import Fraction
from itertools import combinations

from split_graph import sb


def constraints(shape, word, sides=False):
    del word
    if sides:
        raise ValueError('This certificate uses only the spherical foot metric')
    types, tags = shape.split('-')
    groups = []
    count = 0
    for typ in types:
        size = 1 if typ == '3' else 2
        groups.append(list(range(count, count + size)))
        count += size

    distances = {}
    lines = []
    assert 2 * sb(22)[1] < Fraction(7653, 10000)
    for p, q in combinations(range(count), 2):
        distance = f'footD{p}_{q}'
        distances[p, q] = distance
        lines.append(f'(declare-const {distance} Real)')
        lines.append(f'(assert (and (<= 44 {distance})(<= {distance} 180)))')

    for group in groups:
        if len(group) == 2:
            p, q = group
            distance = distances[p, q]
            gap = f'(- a{p} a{q})'
            lines.append(f'(assert (or (= {distance} {gap})(= {distance} (- {gap}))(= {distance} (- 360 {gap}))(= {distance} (+ 360 {gap}))))')

    for edge, (i, j) in enumerate(combinations(range(len(types)), 2)):
        role, reverse = divmod(int(tags[edge]), 2)
        for index_p, p in enumerate(groups[i]):
            for index_q, q in enumerate(groups[j]):
                swap = reverse ^ ((role == 1 and index_p == 1) or (role == 2 and index_q == 1))
                upper, lower = (q, p) if swap else (p, q)
                high, low = f'h{upper}_{edge}', f'h{lower}_{edge}'
                distance = distances[p, q]
                gap = f'(- {high} {low})'
                total = f'(+ {high} {low})'
                lines.append(f'(assert (and (>= {distance} {gap}) (<= {distance} (- 180 {total})) (<= {distance} (+ 180 {total}))))')

    for p, q, r in combinations(range(count), 3):
        a, b, c = distances[p, q], distances[p, r], distances[q, r]
        lines.append(f'(assert (and (<= (+ {a} {b} {c}) 360) (<= {a} (+ {b} {c})) (<= {b} (+ {a} {c})) (<= {c} (+ {a} {b}))))')
    if count == 9:
        lines.append('(assert (or ' + ' '.join(f'(< {d} 59)' for d in distances.values()) + '))')
    return '\n'.join(lines)
