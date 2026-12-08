"""Necessary blocker counts for the two bisectors of an existing parallel pair."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import factorial

from star import frame


@cache
def separating_thresholds():
    """Return pairs A,B with sin(A degrees) - sin(B degrees) > 383/500."""
    def sine_bounds(degrees):
        if degrees < 0:
            lower, upper = sine_bounds(-degrees)
            return -upper, -lower
        if degrees == 90:
            return Fraction(1), Fraction(1)
        low = Fraction(degrees * 314159, 18000000)
        high = Fraction(degrees * 314160, 18000000)

        def series(x, last):
            return sum((-1)**i * x**(2*i+1) / factorial(2*i+1) for i in range(last+1))

        return series(low, 5), series(high, 6)

    table = {angle: sine_bounds(angle) for angle in range(-90, 91)}
    thresholds = []
    for a in range(-45, 91, 15):
        lower = table[a][0]
        separated = [b for b, (_, upper) in table.items() if lower-upper > Fraction(383, 500)]
        if separated:
            thresholds.append((a, max(separated)))
    return thresholds


def feet_by_group(types):
    groups = []
    first = 0
    for group_type in types:
        size = 1 if group_type == '3' else 2
        groups.append(list(range(first, first+size)))
        first += size
    return groups


def number(value):
    return str(value) if value >= 0 else f'(- {-value})'


def scalar(lines, name, expression):
    lines.append(f'(define-fun {name} () Real {expression})')
    return name


def block_count(conditions):
    return '(+ ' + ' '.join(f'(ite {condition} 1 0)' for condition in conditions) + ')'


def magnitude_cuts(lines, blocker, probe_height, outside_height):
    for a, b in separating_thresholds():
        for first, second in ((outside_height, probe_height), (probe_height, outside_height)):
            lines.append(f'(assert (=> {blocker} (or (< {first} {number(a)}) (> {second} {number(b)}))))')


def blockers(shape, word):
    types = shape.split('-')[0]
    groups = feet_by_group(types)
    if sum(map(len, groups)) != 9:
        raise ValueError('The two-bisector blocker count requires nine axes')
    _, orders = frame(shape, word)
    lines = []
    for i, group in enumerate(groups):
        if len(group) != 2:
            continue
        p, q = group
        mid = scalar(lines, f'slotMid{i}', f'(/ (+ a{p} a{q}) 2)')
        diff = scalar(lines, f'slotDiff{i}', f'(- a{p} a{q})')
        ready = [f'(or (>= {diff} 90) (<= {diff} (- 90)))',
                 f'(and (>= {diff} (- 270)) (<= {diff} 270))']
        candidates = [[], []]
        for edge, (j, k) in enumerate(combinations(range(len(groups)), 2)):
            if i not in (j, k):
                continue
            other = k if i == j else j
            ray, orientation = orders[i][other]
            offset = scalar(lines, f'slotOff{i}_{edge}', f'(- {mid} z{i}_{ray})')
            folded = f'(ite (<= {offset} 0) (+ 90 {offset}) (ite (<= {offset} 180) (- 90 {offset}) (- {offset} 270)))'
            height = scalar(lines, f'slotHeight{i}_{edge}', folded)
            for outsider in groups[other]:
                for side in (0, 1):
                    positive = (orientation * (1 if i == j else -1) > 0) != bool(side)
                    signed = height if positive else f'(- {height})'
                    name = f'slotBlock{i}_{side}_{outsider}'
                    lines.append(f'(declare-const {name} Bool)')
                    candidates[side].append(name)
                    magnitude_cuts(lines, name, signed, f'h{outsider}_{edge}')
        for condition, possible in zip(ready, candidates):
            lines.append(f'(assert (=> {condition} (>= {block_count(possible)} 2)))')
        union = [f'(or {a} {b})' for a, b in zip(*candidates)]
        lines.append(f'(assert (=> (and {ready[0]} {ready[1]}) (>= {block_count(union)} 3)))')
    return '\n'.join(lines)
