"""Angular clearance and shared spherical half-sides for a three-doublet frame."""

from itertools import combinations

# The tables use the exact integer bounds of direction-area/sine_metric.py.
KNOTS = {
    "strict": (),
    "three": (15, 35, 60),
    "six": (5, 15, 30, 45, 60, 75),
}


def shared_half_sides(shape, word, profile):
    from sine_metric import knots
    from star import frame

    _, orders = frame(shape, word)
    group_count = len(orders)
    clauses = [
        f"(declare-const halfSide{i}_{j} Real)"
        for i, j in combinations(range(group_count), 2)
    ]
    cutoffs = knots(KNOTS[profile])
    for triple in combinations(range(group_count), 3):
        tag = "_".join(map(str, triple))
        angles = []
        for vertex in triple:
            j, k = [i for i in triple if i != vertex]
            ray_j, sign_j = orders[vertex][j]
            ray_k, sign_k = orders[vertex][k]
            lower, upper = sorted((ray_j, ray_k))
            gap = f"(- z{vertex}_{upper} z{vertex}_{lower})"
            angles.append(gap if sign_j == sign_k else f"(- 180 {gap})")
        excess = f"halfE{tag}"
        clauses.append(f"(define-fun {excess} () Real (/ (- (+ {' '.join(angles)}) 180) 2))")
        logs = []
        for index, value in enumerate([excess] + [f"(- {angle} {excess})" for angle in angles]):
            slack = f"halfSlack{tag}_{index}"
            log = f"halfLog{tag}_{index}"
            logs.append(log)
            clauses.extend((
                f"(define-fun {slack} () Real {value})",
                f"(assert (and (> {slack} 0) (< {slack} 180)))",
                f"(declare-const {log} Real)",
                f"(assert (>= {log} 0))",
            ))
            for angle, lower, upper in cutoffs:
                inside = f"(and (>= {slack} {angle}) (<= {slack} {180-angle}))"
                clauses.append(f"(assert (=> {inside} (<= {log} {upper})))")
                if lower:
                    outside = f"(or (<= {slack} {angle}) (>= {slack} {180-angle}))"
                    clauses.append(f"(assert (=> {outside} (>= {log} {lower})))")
        for index, vertex in enumerate(triple):
            j, k = [i for i in triple if i != vertex]
            left, right = [logs[a+1] for a in range(3) if a != index]
            difference = f"(- (+ {logs[0]} {logs[index+1]}) {left} {right})"
            clauses.append(f"(assert (= halfSide{j}_{k} {difference}))")
    return "\n".join(clauses)


def formula(shape, word, method, timeout=0):
    from coarse_angular import formula as coarse
    from enhanced import formula as fine
    from split_caps import split_constraints
    from upgrade_width import upgrade
    from width_normalization import constraints as widths

    if method in ('three-pair-ordered-span', 'three-pair-nested-exterior', 'three-pair-transport-hemisphere'):
        from grouped_angles import source
        return source(shape, word, method, timeout)
    transported = {'transport-all-pivots': ('side-length-bands', 'all'),
                   'transport-doublets': ('side-length-bands', 'double'),
                   'transport-last-doublet': ('pivot-joint', 'one')}
    if method in transported:
        from universal_turn import constraints as transported_turn
        base, pivots = transported[method]
        source = formula(shape, word, base, timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', transported_turn(shape, word, pivots) + '\n(check-sat)')
    limited = {'limited-joint': 'pivot-joint', 'limited-spherical': 'pivot-spherical',
               'limited-turn': 'pivot-turn', 'limited-joint-174': 'pivot-joint',
               'limited-turn-174': 'pivot-turn'}
    if method in limited:
        from exterior_limit import constraints as exterior_limit
        source = formula(shape, word, limited[method], timeout)
        if '(declare-fun' not in source:
            return source
        cutoff = 174 if method.endswith('-174') else 176
        return source.replace('(check-sat)', exterior_limit(shape, triple_cutoff=cutoff) + '\n(check-sat)')
    if method in ('pivot-joint', 'pivot-spherical', 'pivot-mirror', 'pivot-retained', 'pivot-turn'):
        from pivot_joint import extra_constraints, base_method
        source = formula(shape, word, base_method(method), timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', extra_constraints(shape, word, method) + '\n(check-sat)')
    if method in ('strict-outside', 'narrow-nine-outside'):
        from outside_occupancy import constraints as exterior
        base = 'strict' if method == 'strict-outside' else 'narrow-nine'
        source = formula(shape, word, base, timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', exterior(shape, word) + '\n(check-sat)')
    if method == 'pivot-foot-caps':
        from pivot_foot_caps import constraints as foot_caps
        normalized = upgrade(shape, word)
        source = coarse(normalized, word, timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', foot_caps(normalized) + '\n(check-sat)')
    if method == 'chord-areas':
        from chord_areas import constraints as chord_areas
        normalized = upgrade(shape, word)
        source = formula(normalized, word, 'joined-sides', timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', chord_areas(normalized, word) + '\n(check-sat)')
    if method == 'nested-sides':
        from nested_pivots import constraints as nested
        normalized = upgrade(shape, word)
        source = formula(normalized, word, 'joined-sides', timeout)
        if '(declare-fun' not in source:
            return source
        extra = nested(normalized, word, side=False, logs=True)
        return source.replace('(check-sat)', extra + '\n(check-sat)')
    if method == 'side-length-bands':
        from side_length_bands import constraints as side_lengths
        source = formula(shape, word, 'joined-sides', timeout)
        return source.replace('(check-sat)', side_lengths(shape, word) + '\n(check-sat)')
    if method == 'outsider-ratios':
        from outsider_ratios import constraints as ratios
        source = formula(shape, word, 'strict', timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', ratios(shape, word) + '\n(check-sat)')
    if method == 'narrow-nine':
        from full_width import narrowed
        extra = narrowed(shape, word)
        if extra == '(assert false)':
            return '(set-logic QF_LRA)\n(assert false)\n(check-sat)'
        source = formula(shape, word, 'strict', timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', extra + '\n(check-sat)')
    if method == 'four-pair-replacement':
        from four_pairs import constraints as four_pairs
        from safe_caps import constraints as safe_caps
        source = formula(shape, word, 'strict', timeout)
        normalized = upgrade(shape, word)
        extra = safe_caps(normalized, word) + '\n' + four_pairs(normalized, word)
        return source.replace('(check-sat)', extra + '\n(check-sat)')
    if method in ('six-seed1','six-seed4'):
        seed = int(method[-1])
        return f'(set-option :smt.random_seed {seed})\n'+formula(shape, word, 'six', timeout)
    if method == 'closest-centered':
        from centering import constraints as center
        from close533 import constraints as closest
        from side_order import comparisons
        source = formula(shape, word, 'three', timeout)
        if '(declare-fun' not in source:
            return source
        extra = (comparisons(shape, word), closest(shape, word, global_54=True),
                 center(shape, role_dependent=True))
        return source.replace('(check-sat)', '\n'.join(extra) + '\n(check-sat)')
    if method == 'meridional':
        from transport import constraints as meridional
        source = formula(shape, word, 'strict', timeout)
        if '(declare-fun' not in source:
            return source
        return source.replace('(check-sat)', meridional(shape, word) + '\n(check-sat)')
    if method in ('joined-sides', 'joined-bands', 'polar-volume'):
        from joined_sides import bands, constraints as joined, polar_volume
        source = formula(shape, word, 'determinants', timeout)
        extra = joined(shape)
        if method == 'joined-bands':
            extra += '\n' + bands(shape)
        if method == 'polar-volume':
            extra += '\n' + polar_volume(shape)
        return source.replace('(check-sat)', extra + '\n(check-sat)')
    if method == 'coarse':
        return coarse(shape, word, timeout)
    if method == 'baseline':
        from six_formula import formula as baseline
        if shape.find('-') != 6:
            raise ValueError('The baseline model needs six groups')
        return baseline(shape, word, timeout)
    profiles = {
        'strict': 'strict', 'three': 'three', 'six': 'six',
        'fine-three': 'three', 'fine-six': 'six', 'determinants': 'three',
        'determinants-order': 'three', 'belt': 'three', 'capthree': 'three', 'moments': 'three',
    }
    if method not in profiles:
        raise ValueError(f'Unknown angular test {method}')
    physical_shape = shape
    shape = upgrade(shape, word)
    source = (fine if method.startswith('fine-') else coarse)(shape, word, timeout)
    # The fine angular model returns a closed contradiction for an empty star.
    if '(declare-fun' not in source:
        return source
    extra = [shared_half_sides(shape, word, profiles[method]),
             widths(shape, center_bounds=True), split_constraints(shape)]
    if method.startswith('determinants') or method == 'belt':
        from sine_metric import constraints as shared_sines
        from pluecker_metric import constraints as determinant_relations
        extra.extend((shared_sines(shape, word), determinant_relations(len(shape.split('-')[0]), word)))
    if method == 'capthree':
        from direction_diameter import constraints as cap_constraints
        extra.append(cap_constraints(physical_shape))
    if method == 'moments':
        from sine_metric import constraints as shared_sines
        from moment_circuit import constraints as circuits
        extra.extend((shared_sines(shape, word), circuits(shape, word)))
    if method == 'determinants-order':
        from side_order import comparisons
        from hemisphere import hemisphere
        extra.extend((comparisons(shape, word), hemisphere(len(shape.split('-')[0]), word)))
    if method == 'belt':
        from sine_metric import knots
        kinds = shape.split('-')[0]
        if len(kinds) != 6 or kinds.count('3') != 3:
            raise ValueError('The belt constraint needs the full nine axes')
        _, _, upper = knots((5,))[0]
        for i, j in combinations(range(6), 2):
            terms = []
            for k in range(6):
                if k in (i,j):
                    continue
                det = 'mD'+'_'.join(map(str, sorted((i,j,k))))
                terms.append(f'(< {det} (+ mL{i}_{j} {upper}))')
            extra.append('(assert (or '+' '.join(terms)+'))')
    return source.replace('(check-sat)', '\n'.join(extra)+'\n(check-sat)')
