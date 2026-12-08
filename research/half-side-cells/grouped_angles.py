"""Additional rational angular constraints for three pairs and three singletons."""


def source(shape, word, method, timeout):
    from half_side_words import formula
    from hemisphere import hemisphere

    kinds = shape.split('-')[0]
    if len(kinds) != 6 or kinds.count('3') != 3:
        raise ValueError('These angle bounds require three doublets and three singletons')
    base = {'three-pair-ordered-span': 'strict',
            'three-pair-nested-exterior': 'three',
            'three-pair-transport-hemisphere': 'limited-joint-174'}[method]
    smt = formula(shape, word, base, timeout)
    if '(declare-fun' not in smt:
        return smt
    if method == 'three-pair-transport-hemisphere':
        from universal_turn import constraints as transported
        clauses = [transported(shape, word, 'all'), hemisphere(6, word)]
    elif method == 'three-pair-ordered-span':
        from centering import constraints as centered
        from close533 import constraints as closest
        from side_order import comparisons
        from signed_turn import constraints as signed
        from transport import constraints as meridional, width_constraints

        clauses = [meridional(shape, word, with_span=True), width_constraints(shape),
                   signed(shape, word, split_branches=True), comparisons(shape, word),
                   closest(shape, word, global_54=True), centered(shape, role_dependent=True),
                   hemisphere(6, word)]
    else:
        from exterior_limit import constraints as limits
        from nested_pivots import constraints as nested
        from outside_occupancy import constraints as exterior
        from outsider_ratios import constraints as ratios
        from pivot_foot_caps import constraints as caps
        from side_order import comparisons
        from transport import constraints as meridional, width_constraints

        clauses = [comparisons(shape, word), nested(shape, word, side=True),
                   meridional(shape, word), width_constraints(shape), exterior(shape, word),
                   ratios(shape, word, one_straddled=True), caps(shape),
                   limits(shape, triple_cutoff=174)]
    return smt.replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
