"""Verify transported angle bounds in two-pair frames and their restrictions."""

from itertools import combinations
from math import comb


METHODS = {'transport-all-pivots', 'transport-last-doublet', 'nested-exterior-174', 'ordered-span-turn',
           'strict-transport', 'exterior-transport', 'split-strict', 'joint-star-transport',
           'fine-centered-transport', 'joint-foot-sectors', 'joint-foot-sectors-last',
           'cosine-side-order', 'pivot-midpoint-transport'}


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

    if method == 'split-strict':
        from sector_split import split_sectors
        source = formula(shape, word, 'strict')
        cases = split_sectors(source) if '(declare-fun' in source else [source]
        if any(solve(case) != 'unsat' for case in cases):
            raise ValueError(f'Unresolved sector in {(shape, word)}')
        return
    if method == 'fine-centered-transport':
        from centering import constraints as centered_feet
        from coarse_angular import formula as coarse
        from enhanced import WEIGHTS
        from side_order import comparisons
        from split_caps import split_constraints
        from strict_angles import strict
        from universal_turn import constraints as turn
        from width_normalization import constraints as widths

        source = coarse(shape, word, weights=WEIGHTS)
        clauses = (strict(shape, word), widths(shape, center_bounds=True), split_constraints(shape),
                   comparisons(shape, word), turn(shape, word, 'all'),
                   centered_feet(shape, role_dependent=True))
        source = source.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    elif method in {'cosine-side-order', 'pivot-midpoint-transport'}:
        from side_order import comparisons

        if method == 'cosine-side-order':
            from cosine_side_order import constraints as cosine_order
            source = formula(shape, word, 'strict')
            clauses = [comparisons(shape, word), cosine_order(shape, word)]
        else:
            from exterior_limit import constraints as exterior
            from outside_occupancy import constraints as occupancy
            from pivot_midpoint import constraints as midpoint
            from star_sectors import constraints as joint_sectors
            from universal_turn import constraints as turn
            source = formula(shape, word, 'three')
            clauses = [comparisons(shape, word), occupancy(shape, word), exterior(shape, triple_cutoff=174),
                       midpoint(shape, word), turn(shape, word, 'all'), joint_sectors(shape, word)]
        if '(declare-fun' in source:
            source = source.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    elif method in {'joint-star-transport', 'joint-foot-sectors', 'joint-foot-sectors-last'}:
        from exterior_limit import constraints as exterior_limit
        from outside_occupancy import constraints as occupancy
        from side_order import comparisons
        from star_sectors import constraints as joint_sectors
        from universal_turn import constraints as turn

        source = formula(shape, word, 'three')
        if '(declare-fun' in source:
            star = joint_sectors(shape, word)
            sides = comparisons(shape, word)
            transport = turn(shape, word, 'all')
            outside = occupancy(shape, word)
            capacity = exterior_limit(shape, triple_cutoff=174)
            clauses = [star, sides, transport, outside, capacity]
            if method != 'joint-star-transport':
                from foot_sector_blocks import constraints as foot_sectors
                feet = foot_sectors(shape, word)
                if method == 'joint-foot-sectors-last':
                    clauses = [sides, outside, capacity, star, transport, feet]
                else:
                    clauses.insert(0, feet)
            source = source.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    elif method in {'strict-transport', 'exterior-transport'}:
        from universal_turn import constraints as turn
        from side_order import comparisons
        from outside_occupancy import constraints as occupancy
        from exterior_limit import constraints as exterior_limit
        base = 'strict' if method == 'strict-transport' else 'three'
        source = formula(shape, word, base)
        if '(declare-fun' in source:
            clauses = []
            if method == 'exterior-transport':
                clauses.extend((comparisons(shape, word), occupancy(shape, word),
                                exterior_limit(shape, triple_cutoff=174)))
            clauses.append(turn(shape, word, 'all'))
            source = source.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    elif method == 'nested-exterior-174':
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
