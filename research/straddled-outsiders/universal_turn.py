"""Parallel-transport clearance for any two directions seen from the same pivot."""
from itertools import combinations


def constraints(shape, word, pivots):
    from star import frame

    kinds = shape.split('-')[0]
    count = len(kinds)
    edges = {pair: index for index, pair in enumerate(combinations(range(count), 2))}
    triples = sorted(combinations(range(count), 3), key=lambda triple: sum(1 << i for i in triple))
    _, orders = frame(shape, word)
    feet = []
    first = 0
    for kind in kinds:
        size = 1 + (kind != '3')
        feet.append(range(first, first + size))
        first += size
    if pivots not in ('one', 'double', 'all'):
        raise ValueError('Unknown pivot selection')

    def vertex_angle(vertex, left, right):
        a, sign_left = orders[vertex][left]
        b, sign_right = orders[vertex][right]
        low, high = sorted((a, b))
        gap = f'(- z{vertex}_{high} z{vertex}_{low})'
        return gap if sign_left == sign_right else f'(- 180 {gap})'

    clauses = []
    for pivot in range(count):
        if pivots == 'double' and kinds[pivot] == '3':
            continue
        if pivots == 'one' and pivot != sum(kind != '3' for kind in kinds) - 1:
            continue
        others = [i for i in range(count) if i != pivot]
        for other in others:
            edge = edges[tuple(sorted((pivot, other)))]
            index_sign = 1 if pivot < other else -1
            rank, sign = orders[other][pivot]
            raw_normal = f'z{other}_{rank + (count-1)*(sign*(-index_sign) < 0)}'
            for foot in feet[other]:
                # This predicate selects the negative meridional branch.
                side = (f'(or (and (> a{foot} {raw_normal}) (< a{foot} (+ {raw_normal} 180))) '
                        f'(< a{foot} (- {raw_normal} 180)))')
                if index_sign < 0:
                    side = f'(not {side})'
                height = f'h{foot}_{edge}'
                phase = height if index_sign > 0 else f'(- {height})'
                clauses.append(f'(define-fun taz{pivot}_{foot} () Real '
                               f'(ite {side} (- 90 {phase}) (- {phase} 90)))')

        for left, right in combinations(others, 2):
            turn = f'(- 180 {vertex_angle(left,pivot,right)} {vertex_angle(right,pivot,left)})'
            indices = pivot, left, right
            bit = triples.index(tuple(sorted(indices)))
            parity = sum(a > b for a,b in combinations(indices, 2))
            if ((word >> bit) & 1) ^ (parity & 1):
                turn = f'(- {turn})'
            for p in feet[left]:
                for q in feet[right]:
                    name = f'utr{pivot}_{p}_{q}'
                    clauses.append(f'(define-fun {name} () Real '
                                   f'(+ {turn} (- taz{pivot}_{q} taz{pivot}_{p})))')
                    for center in (-360, 0, 360):
                        low, high = 50*center - 2249, 50*center + 2249
                        clauses.append(f'(assert (or (< {name} (/ {low} 50))'
                                       f'(> {name} (/ {high} 50))))')
    return '\n'.join(clauses)
