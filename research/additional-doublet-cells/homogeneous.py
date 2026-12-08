"""Width and signed outsider height bounds when a pair splits no outsiders."""
from fractions import Fraction
from itertools import combinations


def constraints(shape):
    from parallel_bisectors import feet_by_group
    from split_graph import sb

    # The angular checker permits a rigid perturbation of less than 0.001 degree.
    # Both numerical width and height bounds used below have ample strict slack.
    assert sb(14)[1] < Fraction(153, 200) - Fraction(501, 1000)
    assert sb(14)[0] > 1 - Fraction(153, 200)
    types, codes = shape.split('-')
    groups = feet_by_group(types)
    edges = list(combinations(range(len(groups)), 2))
    outsiders = min(6, sum(map(len, groups)) - 2)
    if outsiders < 5:
        return ''
    lines = []
    for i, group in enumerate(groups):
        if len(group) != 2:
            continue
        incident = [k for k, edge in enumerate(edges) if i in edge]
        if any(int(codes[k]) // 2 == (1 if edges[k][0] == i else 2) for k in incident):
            continue
        p, q = group
        gap = f'(- a{p} a{q})'
        absolute = f'homGap{i}'
        wide = f'wideSector{i}'
        lines.append(f'(define-fun {absolute} () Real (ite (>= {gap} 0) {gap} (- {gap})))')
        lines.append(f'(define-fun {wide} () Bool (and (>= {absolute} 152) (<= {absolute} 208)))')
        limit = (8 - outsiders) * 45
        lines.append(f'(assert (or {wide} (< {absolute} {limit})(> {absolute} {360 - limit})))')
        for k in incident:
            a, b = edges[k]
            other = b if a == i else a
            role, flip = divmod(int(codes[k]), 2)
            for endpoint, foot in enumerate(groups[other]):
                orientation = (1 if i == a else -1) * (1 - 2 * flip)
                if role and endpoint:
                    orientation = -orientation
                signed = f'h{foot}_{k}' if orientation == 1 else f'(- h{foot}_{k})'
                lines.append(f'(assert (=> {wide} (<= {signed} (- 30))))')
    return '\n'.join(lines)
