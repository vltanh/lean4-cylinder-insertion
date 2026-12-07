"""Verify grouped three-doublet exclusions using the no-short-foot-triangle theorem."""
from fractions import Fraction
import sys


def replay(root, shape, word, step, auxiliary, cutoff, seed):
    cutoff = Fraction(*cutoff)
    if not Fraction(51, 200) <= cutoff < 1 or type(step) is not int or step < 1:
        raise ValueError('Invalid triangle cutoff or grid step')
    research = root/'research'
    sys.path[:0] = [str(research/name) for name in (
        'three-doublets', 'two-doublet-coverage', 'direction-area',
        'three-doublet-hemispheres', 'reflected-doublet-cells', 'three-doublet-transfer'
    )]
    from close533 import constraints as closest_pair
    from enhanced import formula
    from foot_triangles import constraints as foot_triangles
    from hemisphere import hemisphere
    from side_order import comparisons
    from split_caps import split_constraints
    from z3replay import solve

    parts = [split_constraints(shape), comparisons(shape, word),
             foot_triangles(shape, word, cutoff, step)]
    if auxiliary.startswith('internal-') or auxiliary in ('cap-normalized', 'cap-fine'):
        from internal_triangles import constraints as internal
        parts.append(internal(shape, cutoff))
    if auxiliary in ('closest','internal-closest','internal-closest-hemisphere'):
        parts.append(closest_pair(shape, word, global_54=True))
    elif auxiliary in ('cap-normalized', 'cap-fine'):
        from equatorial_caps import constraints as cap_constraints
        parts.insert(2, cap_constraints(shape, word, auxiliary == 'cap-fine'))
        parts.append(hemisphere(len(shape.split('-')[0]), word))
        if auxiliary == 'cap-fine':
            from sine_metric import constraints as shared_sides
            parts.append(shared_sides(shape, word))
    elif auxiliary == 'graph-strict-hemisphere':
        from short_graph import graph_cuts
        from strict_angles import strict
        parts.extend([graph_cuts(shape, cutoff), strict(shape, word),
                      hemisphere(len(shape.split('-')[0]), word)])
    elif auxiliary == 'hemisphere':
        parts.append(hemisphere(len(shape.split('-')[0]), word))
    else:
        raise ValueError('Unknown auxiliary constraint')
    if auxiliary == 'internal-closest-hemisphere':
        parts.append(hemisphere(len(shape.split('-')[0]), word))
    smt = formula(shape, word).replace('(check-sat)', '\n'.join(parts) + '\n(check-sat)')
    result = solve(f'(set-option :smt.random_seed {seed})\n' + smt)
    print(shape, word, result, flush=True)
    if result != 'unsat':
        raise ValueError('The three-doublet word remains undecided')
