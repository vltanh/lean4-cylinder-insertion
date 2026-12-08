"""Rational midpoint-angle constraints for six directions with three homogeneous pairs."""
from bisect import bisect_right
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
for dependency in ('reflected-doublet-cells', 'straddled-outsiders', 'three-doublets'):
    sys.path.insert(0, str(HERE.parent / dependency))


@cache
def pair_bounds(first_width, second_width):
    """Return upper supports of the allowed pair of unsigned midpoint errors."""
    from check_capacity import CLEARANCE, sine_bounds
    slopes = ((0, 1), (1, 0), (1, 1), (1, 2), (2, 1), (1, 3), (3, 1),
              (1, 5), (5, 1), (2, 3), (3, 2), (3, 4), (4, 3))

    def cosine_upper(tick):
        return sine_bounds(720 - tick)[1]

    # Widths and midpoint errors use degrees. Bin endpoints use eighths of a degree.
    negative = [-cosine_upper(j + 4 * second_width) for j in range(841)]
    if negative != sorted(negative):
        raise ValueError('Cosine table is not decreasing')
    rectangles = []
    for i in range(841):
        stop = bisect_right(negative, cosine_upper(i + 4 * first_width) - CLEARANCE)
        if stop:
            rectangles.append((i + 1, stop))
    return [(a, b, max(a * x + b * y for x, y in rectangles)) for a, b in slopes]


def assertions(shape, word, layout=None, complement=False, excluded_layouts=()):
    """Render a self-contained set of clauses, including the folded ray declarations."""
    from star import frame
    kinds, codes = shape.split('-')
    if (len(kinds) != 6 or kinds.count('0') != 3 or kinds.count('3') != 3
            or len(codes) != 15 or set(codes) - set('01') or not 0 <= word < (1 << 20)):
        raise ValueError('Expected three homogeneous width-45 pairs and three singletons')
    _, orders = frame(shape, word)
    widths = [45 if kind == '0' else 0 for kind in kinds]
    edges = dict(zip(combinations(range(6), 2), map(int, codes)))
    lines = []
    selected = []
    singleton_cuts = []
    if layout is not None and len(layout) != 3:
        raise ValueError('Expected three singleton circular cuts')

    def declare(variable, lower, upper):
        lines.append(f'(declare-const {variable} Real)')
        lines.append(f'(assert (and (<= {lower} {variable}) (<= {variable} {upper})))')

    def put(clause):
        lines.append(f'(assert {clause})')

    def ray(i, j):
        return f'z{i}_{orders[i][j][0]}'

    def deviation(i, j):
        return f'dev{i}_{orders[i][j][0]}'

    def facing(i, j):
        sign = 1 - 2 * edges[tuple(sorted((i, j)))]
        return orders[i][j][1] * sign

    def angle(i, j, k, signed):
        left, right = sorted((j, k), key=lambda vertex: orders[i][vertex][0])
        gap = f'(- {ray(i, right)} {ray(i, left)})'
        signs = (facing(i, j), facing(i, k)) if signed else (orders[i][j][1], orders[i][k][1])
        return gap if signs[0] == signs[1] else f'(- 180 {gap})'

    for i in range(6):
        ordered = sorted(orders[i], key=lambda j: orders[i][j][0])
        middle = f'mid{i}'
        declare(middle, 0, 720)
        for j in ordered:
            declare(ray(i, j), 0, 180)
            declare(deviation(i, j), 0, 105)
        put(f'(= {ray(i, ordered[0])} 0)')
        for j, k in zip(ordered, ordered[1:]):
            put(f'(<= {ray(i, j)} {ray(i, k)})')

        circle = sorted(ordered, key=lambda j: orders[i][j][0] + 5 * (facing(i, j) < 0))
        ranks = [orders[i][j][0] + 5 * (facing(i, j) < 0) for j in circle]
        alternatives = []
        for start in range(5):
            gap = ranks[start] - ranks[start - 1] + (10 if start == 0 else 0)
            if widths[i] and gap < 5:
                continue
            clauses = []
            for position, j in enumerate(circle):
                displacement = 180 * (facing(i, j) < 0) + 360 * (position < start)
                signed_ray = f'(+ {ray(i, j)} {displacement})'
                e = deviation(i, j)
                clauses.extend((f'(<= (- {middle} {signed_ray}) {e})',
                                f'(<= (- {signed_ray} {middle}) {e})'))
            alternatives.append('(and ' + ' '.join(clauses) + ')')
        if widths[i] == 0:
            singleton_cuts.append(alternatives)
        if layout is not None and widths[i] == 0:
            selected.append(alternatives[layout[len(selected)]])
            if not complement:
                continue
        put('(or ' + ' '.join(alternatives) + ')' if alternatives else 'false')
        for j, k in combinations(ordered, 2):
            arc = angle(i, j, k, True)
            a, b = deviation(i, j), deviation(i, k)
            put(f'(and (<= {arc} (+ {a} {b})) (<= (- {a} {b}) {arc}) '
                f'(<= (- {b} {a}) {arc}) (<= (+ {a} {b} {arc}) 360))')

    for i, j, k in combinations(range(6), 3):
        a, b, c = angle(i, j, k, False), angle(j, i, k, False), angle(k, i, j, False)
        put(f'(and (> (+ {a} {b} {c}) 180) (< (+ {a} {b}) (+ 180 {c})) '
            f'(< (+ {a} {c}) (+ 180 {b})) (< (+ {b} {c}) (+ 180 {a})))')
    for i, j in combinations(range(6), 2):
        for a, b, cap in pair_bounds(widths[i], widths[j]):
            put(f'(<= (+ (* {8*a} {deviation(i, j)}) (* {8*b} {deviation(j, i)})) {cap})')
    if selected:
        chosen = '(and ' + ' '.join(selected) + ')'
        put('(not ' + chosen + ')' if complement else chosen)
    for cuts in excluded_layouts:
        if len(cuts) != 3 or any(type(i) is not int or not 0 <= i < 5 for i in cuts):
            raise ValueError('Expected three valid singleton circular cuts')
        clauses = [choices[i] for choices, i in zip(singleton_cuts, cuts)]
        put('(not (and ' + ' '.join(clauses) + '))')
    return '\n'.join(lines)


def formula(shape, word, timeout=0):
    return ('(set-logic QF_LRA)\n' + (f'(set-option :timeout {timeout})\n' if timeout else '')
            + assertions(shape, word) + '\n(check-sat)\n')
