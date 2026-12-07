"""Use the opposite chord products of four oriented directions as triangle sides."""
from itertools import combinations
from joined_sides import number


def constraints(shape, word):
    count = len(shape.split('-')[0])
    triples = sorted(combinations(range(count), 3), key=lambda t: sum(1 << i for i in t))
    orientations = {t: (word >> j) & 1 for j, t in enumerate(triples)}
    clauses = []
    for i, j in combinations(range(count), 2):
        for bit, operation in enumerate('+-'):
            score = f'({operation} (* 2 mL{i}_{j}) halfSide{i}_{j})'
            clauses.append(f'(define-fun clr{i}{j}_{bit} () Real {score})')

    for quad in combinations(range(count), 4):
        tag = ''.join(map(str, quad))
        signs = {}
        determinants = []
        for index, vertex in enumerate(quad):
            opposite = tuple(v for v in quad if v != vertex)
            signs[vertex] = orientations[opposite] ^ (index % 2)
            determinants.append('mD' + '_'.join(map(str, opposite)))

        def chord(i, j):
            return f'clr{i}{j}_{signs[i] ^ signs[j]}'

        a, b, c, d = quad
        pairings = ((a, b, c, d), (a, c, b, d), (a, d, b, c))
        opposite_products = []
        for index, (i, j, k, l) in enumerate(pairings):
            name = f'clo{tag}_{index}'
            product = f'(+ {chord(i,j)} {chord(k,l)})'
            clauses.append(f'(define-fun {name} () Real {product})')
            opposite_products.append(name)

        for size in range(1, 5):
            # Constants are rounded down by integer comparisons with powers of two.
            pair_constant = (size**64).bit_length() - 1 - 64
            power = (4*size)**96 // 3**48
            symmetric_constant = power.bit_length() - 1 - 192
            for subset in combinations(determinants, size):
                total = subset[0] if size == 1 else f'(+ {" ".join(subset)})'
                for x, y in combinations(opposite_products, 2):
                    rhs = f'(+ {x} {y} {number(pair_constant)})'
                    clauses.append(f'(assert (>= (* 4 {total}) (* {size} {rhs})))')
                rhs = f'(+ {" ".join(opposite_products)} {number(symmetric_constant)})'
                clauses.append(f'(assert (>= (* 6 {total}) (* {size} {rhs})))')
    return '\n'.join(clauses)
