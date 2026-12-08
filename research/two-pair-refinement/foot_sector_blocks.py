"""Bound all incident azimuths jointly with the retained tangency feet."""

from functools import cache
from itertools import permutations, product

from star import add, angle_bounds, available, close, frame


@cache
def sector_matrices(key):
    kind, ranges = key
    width = len(ranges)
    feet = len(ranges[0])
    size = width + feet
    base = [[0 if i == j else 2000 for j in range(size)] for i in range(size)]
    for j in range(width - 1):
        add(base, j + 1, j, 0)
    add(base, 0, width - 1, 180)
    matrices = []
    for sectors in product(*available(key)):
        common = [row.copy() for row in base]
        for endpoint, sector in enumerate(sectors):
            foot = width + endpoint
            start = sector % width
            shift = 180 * (sector // width)
            add(common, foot, start, -shift)
            add(common, (start + 1) % width, foot, shift + 180 * (start == width - 1))
            for ray, endpoints in enumerate(ranges):
                angle_bounds(common, ray, foot, sector, *endpoints[endpoint], width)
        for reverse in range(feet):
            matrix = [row.copy() for row in common]
            if feet == 2:
                a, b = width + reverse, width + 1 - reverse
                lower = (45, 99, 152)[kind]
                add(matrix, a, b, 360 - lower)
                add(matrix, b, a, -lower)
            if close(matrix):
                matrices.append(matrix)
    return matrices


def constraints(shape, word, all_stars=False):
    keys, _ = frame(shape, word)
    width = len(keys) - 1
    first = 0
    clauses = []
    for pivot, key in enumerate(keys):
        size = 1 + (key[0] != 3)
        names = [f'z{pivot}_{j}' for j in range(width)]
        names.extend(f'a{foot}' for foot in range(first, first + size))
        first += size
        if size == 1 and not all_stars:
            continue
        matrices = sector_matrices(key)
        if not matrices:
            return '(assert false)'
        pairs = [(j, k) for j, k in permutations(range(width + size), 2)
                 if all_stars or j >= width or k >= width]
        upper = [max(matrix[j][k] for matrix in matrices) for j, k in pairs]

        def bound(j, k, limit):
            value = str(limit) if limit >= 0 else f'(- {-limit})'
            return f'(<= (- {names[k]} {names[j]}) {value})'

        for (j, k), limit in zip(pairs, upper):
            if limit < (0 if k < j < width else 360):
                clauses.append('(assert ' + bound(j, k, limit) + ')')
        alternatives = []
        for matrix in matrices:
            conditions = [bound(j, k, matrix[j][k]) for (j, k), limit in zip(pairs, upper)
                          if matrix[j][k] < limit]
            if not conditions:
                break
            alternatives.append('(and ' + ' '.join(conditions) + ')')
        else:
            clauses.append('(assert (or ' + ' '.join(alternatives) + '))')
    return '\n'.join(clauses)
