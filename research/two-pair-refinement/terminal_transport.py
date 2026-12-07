"""Verify transported angle bounds in two-pair frames and their restrictions."""

from itertools import combinations
from math import comb


METHODS = {'transport-all-pivots', 'transport-last-doublet', 'nested-exterior-174', 'ordered-span-turn'}


def check_terminal(shape, word, method):
    from half_side_words import formula
    from z3replay import solve

    kinds, codes = shape.split('-')
    n = len(kinds)
    if (n not in (6, 7) or kinds.count('3') != n-2 or set(kinds) - set('0123')
            or len(codes) != comb(n, 2) or set(codes) - set('012345')
            or type(word) is not int or not 0 <= word < (1 << comb(n, 3))
            or method not in METHODS or (n == 6 and method != 'transport-all-pivots')):
        raise ValueError(f'Invalid angular record {(shape, word, method)}')
    for (i, j), code in zip(combinations(range(n), 2), map(int, codes)):
        role = code // 2
        if (role == 1 and kinds[i] == '3') or (role == 2 and kinds[j] == '3'):
            raise ValueError('A singleton cannot straddle another group')

    if method == 'nested-exterior-174':
        from exterior_limit import constraints as exterior_limit
        from nested_pivots import constraints as nested
        from outside_occupancy import constraints as exterior
        from outsider_ratios import constraints as ratios
        from pivot_foot_caps import constraints as foot_caps
        from side_order import comparisons
        from transport import constraints as meridional, width_constraints

        source = formula(shape, word, 'three')
        if '(declare-fun' in source:
            clauses = (comparisons(shape, word), nested(shape, word, side=True),
                       meridional(shape, word), width_constraints(shape), exterior(shape, word),
                       ratios(shape, word, one_straddled=True), foot_caps(shape),
                       exterior_limit(shape, triple_cutoff=174))
            source = source.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    elif method == 'ordered-span-turn':
        from centering import constraints as centered_feet
        from close533 import constraints as closest_pair
        from hemisphere import hemisphere
        from side_order import comparisons
        from signed_turn import constraints as signed_turn
        from transport import constraints as meridional, width_constraints

        source = formula(shape, word, 'strict')
        if '(declare-fun' in source:
            clauses = (meridional(shape, word, with_span=True), width_constraints(shape),
                       signed_turn(shape, word, split_branches=True), comparisons(shape, word),
                       closest_pair(shape, word, global_54=True),
                       centered_feet(shape, role_dependent=True), hemisphere(n, word))
            source = source.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    else:
        source = formula(shape, word, method)
    if solve(source) != 'unsat':
        raise ValueError(f'Unresolved angular record {(shape, word, method)}')
