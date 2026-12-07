"""Four-antipodal tests with centered wide doublets and original axes."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product

from split_graph import sb


def constraints(shape, role_dependent=False):
    types, edge_tags = shape.split('-')
    size = len(types)
    width = 140 if role_dependent else 141
    clearance = Fraction(7653, 10000) if role_dependent else Fraction(153, 200)
    min_norm = 4 * (1 - clearance)
    assert sb(Fraction(width, 2))[0] > min_norm
    assert 2 * sb(Fraction(180 - width, 2))[1] < clearance

    groups = []
    first = 0
    for kind in types:
        count = 1 if kind == '3' else 2
        groups.append(list(range(first, first + count)))
        first += count
    edge_index = {pair: e for e, pair in enumerate(combinations(range(size), 2))}

    wide = {}
    for i, kind in enumerate(types):
        if kind == '3':
            continue
        if kind == '2':
            wide[i] = 'true'
            continue
        p, q = groups[i]
        gap = f'(- a{p} a{q})'
        other = 360 - width
        wide[i] = (f'(or (and (>= {gap} {width})(<= {gap} {other}))'
                   f'(and (>= {gap} (- {other}))(<= {gap} (- {width}))))')

    declarations = []

    @lru_cache(None)
    def may_fail(i, choice_i, j, choice_j):
        # A choice of -1 denotes the centered pair.
        e = edge_index[i, j]
        role, reverse = divmod(int(edge_tags[e]), 2)
        if choice_i == choice_j == -1:
            if not role_dependent:
                return 'false'
            if role:
                inner = i if role == 2 else j
                return 'false' if wide[inner] == 'true' else f'(not {wide[inner]})'
            return f'(not (and {wide[i]} {wide[j]}))'

        tag = f'cb{i}_{choice_i+1}_{j}_{choice_j+1}'
        if choice_i >= 0 and choice_j >= 0:
            p, q = groups[i][choice_i], groups[j][choice_j]
            swap = reverse ^ ((role == 1 and choice_i == 1) or (role == 2 and choice_j == 1))
            if swap:
                p, q = q, p
            h, l = f'h{p}_{e}', f'h{q}_{e}'
            condition = f'(and (> {h} 0) (< {l} 0) (< (+ {h} {l}) 77) (> (+ {h} {l}) (- 77)))'
        else:
            if choice_i == -1:
                center, singleton = i, groups[j][choice_j]
            else:
                center, singleton = j, groups[i][choice_i]
            outer = role == (1 if center == i else 2)
            p, q = groups[center]
            b, c = f'h{singleton}_{e}', f'(+ h{p}_{e} h{q}_{e})'
            positive, negative = ('>', '<') if outer else ('<', '>')
            condition = f'(or (and (> {b} 0) ({positive} {c} 0))(and (< {b} 0) ({negative} {c} 0)))'
            if role_dependent and not outer and wide[center] != 'true':
                condition = f'(or (not {wide[center]}) {condition})'
        declarations.append(f'(declare-const {tag} Bool)')
        declarations.append(f'(assert (=> {tag} {condition}))')
        return tag

    clauses = []
    for indices in combinations(range(size), 4):
        options = [range(-int(i in wide), len(groups[i])) for i in indices]
        for choices in product(*options):
            if -1 not in choices:
                continue
            alternatives = []
            if not role_dependent:
                alternatives += [f'(not {wide[i]})' for i,c in zip(indices, choices)
                                 if c == -1 and wide[i] != 'true']
            for x, y in combinations(range(4), 2):
                edge = may_fail(indices[x], choices[x], indices[y], choices[y])
                if edge != 'false':
                    alternatives.append(edge)
            clauses.append('(assert (or ' + ' '.join(alternatives) + '))')
    return '\n'.join(declarations + clauses)
