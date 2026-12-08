"""Safe arcs for a singleton after deleting another singleton in a two-pair frame."""
from itertools import permutations

from parallel_bisectors import feet_by_group


def constraints(shape):
    kinds = shape.split('-')[0]
    if len(kinds) != 7 or kinds.count('3') != 5 or set(kinds) - set('0123'):
        raise ValueError('Singleton replacement requires two doublets and five singletons')
    groups = feet_by_group(kinds)
    singletons = [i for i, kind in enumerate(kinds) if kind == '3']
    clauses = []
    for pivot, drop in permutations(singletons, 2):
        foot = groups[pivot][0]
        retained = [q for i, group in enumerate(groups) if i not in (pivot, drop) for q in group]
        # The length of the common lifted arc is min(left slacks) + min(right slacks).
        split = f'drop{drop}pivot{pivot}'
        clauses.append(f'(declare-const {split} Real)')
        left = ' '.join(f'(< slackL{foot}x{q} {split})' for q in retained)
        right = ' '.join(f'(< (+ slackR{foot}x{q} {split}) (/ 45001 1000))' for q in retained)
        clauses.extend([f'(assert (or {left}))', f'(assert (or {right}))'])
    return '\n'.join(clauses)


def check(shape, word, midpoint=False):
    from coarse_angular import formula
    from safe_caps import constraints as safe_arcs
    from side_order import comparisons
    from split_caps import split_constraints
    from strict_angles import strict
    from transport import constraints as transport
    from width_normalization import constraints as widths
    from z3replay import solve

    if type(word) is not int or not 0 <= word < 1 << 35:
        raise ValueError('Invalid seven-direction determinant word')
    clauses = [strict(shape, word), widths(shape, center_bounds=True), split_constraints(shape)]
    if midpoint:
        from outside_occupancy import constraints as occupancy
        from pivot_midpoint import constraints as pivot_midpoint
        clauses.extend([occupancy(shape, word), pivot_midpoint(shape, word), comparisons(shape, word),
                        transport(shape, word), safe_arcs(shape, word, 'J'), constraints(shape)])
    else:
        clauses.extend([safe_arcs(shape, word, 'J'), constraints(shape), comparisons(shape, word),
                        transport(shape, word)])
    source = formula(shape, word).replace('(check-sat)', '\n'.join(clauses) + '\n(check-sat)')
    if solve(source) != 'unsat':
        raise ValueError(f'Unresolved singleton replacement {shape} {word}')
