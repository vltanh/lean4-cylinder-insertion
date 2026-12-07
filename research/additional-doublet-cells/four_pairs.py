"""Simultaneous replacement of singleton axes to create four doublets."""
from itertools import combinations


def constraints(shape, word):
    """Call after safe_caps.constraints so its signed side and slack variables exist."""
    from parallel_bisectors import feet_by_group

    types, codes = shape.split('-')
    groups = feet_by_group(types)
    n = len(types)
    index = {edge:k for k, edge in enumerate(combinations(range(n), 2))}
    singleton = [i for i in range(n) if len(groups[i]) == 1]
    statements = []
    for i in singleton:
        p = groups[i][0]
        for j in singleton:
            if i == j:
                continue
            q = groups[j][0]
            e = index[min(i,j),max(i,j)]
            sign = (1 if i < j else -1) * (1 - 2 * (int(codes[e]) & 1))
            h = f'h{p}_{e}' if sign == 1 else f'(- h{p}_{e})'
            far = f'(- 180 (* 2 {h}))'
            cw = f'cw{p}x{q}'
            statements.append(f'(define-fun gainLeft{p}x{q} () Real (ite {cw} {far} 0))')
            statements.append(f'(define-fun gainRight{p}x{q} () Real (ite {cw} 0 {far}))')
    for kept in combinations(range(n), 5):
        singles = [i for i in kept if i in singleton]
        if len(singles) < 2:
            continue
        subset = 'x'.join(map(str, kept))
        for fixed in singles:
            pivots = set(singles) - {fixed}
            small = []
            for i in sorted(pivots):
                p = groups[i][0]
                threshold = f'room{p}x{fixed}x{subset}'
                statements.append(f'(declare-const {threshold} Real)')
                left, right = [], []
                for j in kept:
                    if i == j:
                        continue
                    for q in groups[j]:
                        l,r = (('gainLeft','gainRight') if j in pivots else ('slackL','slackR'))
                        left.append(f'(< {l}{p}x{q} {threshold})')
                        right.append(f'(< (+ {r}{p}x{q} {threshold}) (/ 45001 1000))')
                small.append('(and (or '+' '.join(left)+') (or '+' '.join(right)+'))')
            statements.append('(assert (or '+' '.join(small)+'))')
    return '\n'.join(statements)
