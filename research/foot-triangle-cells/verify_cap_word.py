"""Replay the additional geometric cuts on a full, nine-axis frame."""
from fractions import Fraction
import sys

def replay(root, shape, word, method, seed):
    modes = {'ic', 'ph', 'wih', 'idh', 'wic', 'weih', 'wejhc', 'nic', 'nywih', 'vnywih', 'Uvnywih', 'UF', 'Ucoarse', 'UcoarseN', 'base', 'ihs', 'F'}
    if method not in modes or type(seed) is not int or not 0 <= seed < 2**31:
        raise ValueError('Unknown proof recipe')
    if len(shape.split('-')[0]) != 6 or shape.split('-')[0].count('3') != 3:
        raise ValueError('Expected three pairs and three singletons')
    sys.path[:0] = [str(root/'research'/directory) for directory in (
        'three-doublets', 'two-doublet-coverage', 'direction-area', 'three-doublet-hemispheres',
        'reflected-doublet-cells', 'three-doublet-transfer', 'foot-triples', 'wide-doublet-cells', 'one-doublet-cells', 'additional-doublet-cells')]
    from enhanced import formula
    from foot_triangles import constraints as triangles
    from side_order import comparisons
    from split_caps import split_constraints
    from z3replay import solve

    if method.startswith('U'):
        from upgrade_width import upgrade
        shape = upgrade(shape, word)
        method = method[1:]

    if method in ('coarse', 'coarseN'):
        from coarse_angular import formula as coarse_angular
        source = coarse_angular(shape, word)
        if method == 'coarseN':
            from width_normalization import constraints as widths
            clauses = widths(shape, center_bounds=True) + '\n' + split_constraints(shape)
            source = source.replace('(check-sat)', clauses + '\n(check-sat)')
    elif method == 'F':
        from fixed_directions import formula as paired_extrema
        source = paired_extrema(shape, word)
    else:
        source = formula(shape, word)
    if 'declare-fun' in source and method not in ('base','F','coarse','coarseN'):
        cutoff = Fraction(51,200) if 'd' in method else Fraction(32,125)
        parts = [split_constraints(shape), comparisons(shape, word),
                 triangles(shape, word, cutoff, 3 if 'h' in method else 2)]
        if 'i' in method:
            from internal_triangles import constraints as internal
            parts.append(internal(shape, cutoff))
        if 'd' in method:
            from doublet_neighbors import constraints as doublets
            parts.append(doublets(shape, cutoff))
        if 'c' in method:
            from close533 import constraints as closest
            parts.append(closest(shape, word, global_54=True))
        if 'h' in method:
            from hemisphere import hemisphere
            parts.append(hemisphere(6, word))
        if 's' in method:
            from sine_metric import constraints as metric
            parts.append(metric(shape, word))
        if 'w' in method:
            from wide_caps import constraints as wide
            parts.insert(1, wide(shape, word, 'J' if 'j' in method else ''))
        if 'p' in method:
            from poles import constraints as poles
            parts.append(poles(shape, word))
        if 'e' in method:
            from extrema import constraints as extrema
            parts.append(extrema(shape, word, seed, 2 if 'j' in method else 4, 'j' in method))
        if 'v' in method:
            from width_support import constraints as width_support
            parts.append(width_support(shape))
        if 'n' in method:
            from width_normalization import constraints as normalized_widths
            parts.append(normalized_widths(shape, center_bounds='y' in method))
        source = source.replace('(check-sat)', '\n'.join(parts) + '\n(check-sat)')
    result = solve(f'(set-option :smt.random_seed {seed})\n' + source)
    print(shape, word, result, flush=True)
    if result != 'unsat':
        raise ValueError('An additional geometric word remains undecided')
