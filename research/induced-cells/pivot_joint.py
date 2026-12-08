"""Combine spherical and parallel-pair constraints in one transverse frame."""


def base_method(method):
    return {'pivot-turn': 'side-length-bands', 'pivot-joint': 'narrow-nine-outside',
            'pivot-spherical': 'joined-sides',
            'pivot-mirror': 'strict-outside',
            'pivot-retained': 'strict-outside'}[method]


def extra_constraints(shape, word, method):
    from close533 import constraints as closest
    from full_width import narrowed
    from outside_occupancy import constraints as exterior
    from outsider_ratios import constraints as ratios
    from pivot_foot_caps import constraints as foot_caps
    from quant_center import constraints as centered
    from side_order import comparisons
    from transport import constraints as meridional, width_constraints

    if method == 'pivot-turn':
        from side_cells import constraints as side_cells
        from signed_turn import constraints as signed_turn
        count = len(shape.split('-')[0])
        clauses = [exterior(shape, word), narrowed(shape, word), foot_caps(shape),
                   ratios(shape, word, one_straddled=True),
                   meridional(shape, word, with_span=True, with_blocks=True), width_constraints(shape),
                   signed_turn(shape, word, split_branches=True), side_cells(count, word),
                   closest(shape, word, global_54=True), centered(shape, word)]
    elif method == 'pivot-spherical':
        clauses = [exterior(shape, word), ratios(shape, word, one_straddled=True),
                   foot_caps(shape), narrowed(shape, word)]
    elif method == 'pivot-mirror':
        clauses = [comparisons(shape, word), centered(shape, word),
                   closest(shape, word, global_54=True), foot_caps(shape), narrowed(shape, word)]
    else:
        clauses = [meridional(shape, word, with_span=True, with_blocks=True), width_constraints(shape),
                   ratios(shape, word, one_straddled=True), foot_caps(shape), comparisons(shape, word)]
    return '\n'.join(clauses)
