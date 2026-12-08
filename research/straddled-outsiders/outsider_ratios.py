"""Direction-angle bounds from two tangency feet near incoming common-normal equators."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations


@lru_cache(None)
def check_constants():
    from nested_pivots import check_constant
    from split_graph import sb

    check_constant()
    clearance = Fraction(7653, 10000)
    assert sb(13)[1] < 1-clearance < sb(Fraction(68, 5))[0]
    assert sb(Fraction(248, 5))[1] < clearance


def constraints(shape, word, one_straddled=False):
    """Use the ordinary azimuth and signed-height variables of the angular model."""
    from star import frame

    check_constants()
    kinds, codes = shape.split('-')
    group_count = len(kinds)
    edges = list(combinations(range(group_count), 2))
    indices = {edge: index for index, edge in enumerate(edges)}
    feet = []
    first = 0
    for kind in kinds:
        size = 1 + (kind != '3')
        feet.append(range(first, first + size))
        first += size

    arcs = set()
    for (i, j), code in zip(edges, map(int, codes)):
        if code // 2 == 1:
            arcs.add((i, j))
        if code // 2 == 2:
            arcs.add((j, i))
    _, orders = frame(shape, word)

    def acute_angle(i, j, k):
        lower, upper = sorted((orders[i][j][0], orders[i][k][0]))
        gap = f'(- z{i}_{upper} z{i}_{lower})'
        return f'(ite (<= {gap} 90) {gap} (- 180 {gap}))'

    def conclusion(small, large):
        return (f'(and (< (* 10000 {small}) (* 4845 {large}))'
                f' (< {small} 28) (> {large} 36))')

    clauses = []
    for pivot in range(group_count):
        outsiders = [i for i in range(group_count) if i != pivot]
        for left, right in combinations(outsiders, 2):
            first_straddled = (pivot, left) in arcs
            second_straddled = (pivot, right) in arcs
            if not (first_straddled or second_straddled):
                continue
            if not one_straddled and not (first_straddled and second_straddled):
                continue
            edge = indices[left, right]
            relative_left = indices[tuple(sorted((pivot, left)))]
            relative_right = indices[tuple(sorted((pivot, right)))]
            role, bit = divmod(int(codes[edge]), 2)
            left_angle = acute_angle(left, pivot, right)
            right_angle = acute_angle(right, pivot, left)
            for x, p in enumerate(feet[left]):
                for y, q in enumerate(feet[right]):
                    flipped = (role == 1 and x == 1) or (role == 2 and y == 1)
                    positive = (bit == 0) != flipped
                    guards = []
                    for known, foot, incoming in ((first_straddled, p, relative_left),
                                                  (second_straddled, q, relative_right)):
                        if not known:
                            height = f'h{foot}_{incoming}'
                            guards.append(f'(and (>= {height} (- 13)) (<= {height} 13))')
                    cases = (
                        (f'({">=" if positive else "<="} h{q}_{edge} 0)',
                         conclusion(right_angle, left_angle)),
                        (f'({"<=" if positive else ">="} h{p}_{edge} 0)',
                         conclusion(left_angle, right_angle)),
                    )
                    for sign_test, result in cases:
                        condition = ('(and ' + ' '.join([*guards, sign_test]) + ')'
                                     if guards else sign_test)
                        clauses.append(f'(assert (=> {condition} {result}))')
    return '\n'.join(clauses)
