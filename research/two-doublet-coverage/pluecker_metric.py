"""Necessary bounds on the magnitudes of products in Grassmann–Plücker relations."""
from itertools import combinations


def constraints(n, word):
    triples = sorted(combinations(range(n), 3), key=lambda t: sum(1 << i for i in t))
    index = {triple: i for i, triple in enumerate(triples)}

    def determinant(i, j, k):
        triple = tuple(sorted((i, j, k)))
        sign = ((word >> index[triple]) & 1) ^ (i > j) ^ (i > k) ^ (j > k)
        name = 'mD' + '_'.join(map(str, triple))
        return name, sign

    clauses = set()
    for i, j in combinations(range(n), 2):
        for quadruple in combinations(range(n), 4):
            if i in quadruple and j in quadruple:
                continue
            parts = [[], []]
            for k, vertex in enumerate(quadruple):
                if vertex in (i, j):
                    continue
                left, sign_left = determinant(i, j, vertex)
                other = [v for v in quadruple if v != vertex]
                right, sign_right = determinant(*other)
                sign = sign_left ^ sign_right ^ (k % 2)
                parts[sign].append(f'(+ {left} {right})')
            if not all(parts):
                # Nonzero terms of a single sign cannot sum to zero.
                return '(assert false)'
            for part, opposite in (parts, reversed(parts)):
                for term in part:
                    if len(opposite) == 1:
                        clauses.add(f'(assert (< {opposite[0]} {term}))')
                    else:
                        # 16*log2(2) = 16 and 3**16 < 2**26.
                        bound = 16 if len(opposite) == 2 else 26
                        alternatives = ' '.join(f'(<= {t} (+ {term} {bound}))'
                                                for t in opposite)
                        clauses.add(f'(assert (or {alternatives}))')
    return '\n'.join(sorted(clauses))
