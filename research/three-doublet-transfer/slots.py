"""Necessary blockers for inserting the antipode of an endpoint into an existing doublet."""
from itertools import combinations


def blockers(shape):
    types, codes = shape.split('-')
    groups = []
    total = 0
    for t in types:
        count = 1 if t == '3' else 2
        groups.append(list(range(total, total + count)))
        total += count
    if total != 9 or len(types) != 6 or types.count('3') != 3:
        raise ValueError(shape)

    edges = list(combinations(range(len(types)), 2))
    constraints = []
    for i, group in enumerate(groups):
        if len(group) != 2:
            continue
        p, q = group
        diff = f'(- a{p} a{q})'
        eligible = f'(or (and (>= {diff} (- 135)) (<= {diff} 135)) (>= {diff} 225) (<= {diff} (- 225)))'
        for endpoint, foot in enumerate(group):
            neighbors = []
            for j, other in enumerate(groups):
                if i == j:
                    continue
                e = edges.index(tuple(sorted((i,j))))
                role, reverse = divmod(int(codes[e]), 2)
                for k, outside in enumerate(other):
                    left, right = (endpoint,k) if i < j else (k,endpoint)
                    direction = reverse ^ (role == 1 and left == 1) ^ (role == 2 and right == 1)
                    positive, negative = (outside,foot) if bool(direction) == (i<j) else (foot,outside)
                    neighbors.append(f'(and (> h{positive}_{e} 0) (< h{negative}_{e} 0))')
            size = '(+ ' + ' '.join(f'(ite {v} 1 0)' for v in neighbors) + ')'
            constraints.append(f'(assert (=> {eligible} (>= {size} 2)))')
    return '\n'.join(constraints)
