"""Every four nonparallel axes must include an antipodal conflict."""
from itertools import combinations, product


def constraints(shape):
    types, tags = shape.split('-')
    groups = []
    count = 0
    for t in types:
        size = 1 if t == '3' else 2
        groups.append(list(range(count, count + size)))
        count += size
    statements = []
    vertex = {}
    for e, ((i, j), tag) in enumerate(zip(combinations(range(len(groups)), 2), map(int, tags))):
        role, reverse = divmod(tag, 2)
        for a, p in enumerate(groups[i]):
            for b, q in enumerate(groups[j]):
                swapped = reverse ^ ((role == 1 and a == 1) or (role == 2 and b == 1))
                high, low = (q, p) if swapped else (p, q)
                h = f'h{high}_{e}'
                l = f'h{low}_{e}'
                edge = f'fourConflict{p}_{q}'
                vertex[p,q] = edge
                statements.append(f'(declare-const {edge} Bool)')
                statements.append(f'(assert (=> {edge} (and (> {h} 0) (< {l} 0) (< (+ {h} {l}) 77) (> (+ {h} {l}) (- 77)))))')
    for group_ids in combinations(range(len(groups)), 4):
        for vertices in product(*(groups[i] for i in group_ids)):
            edges = [vertex[p,q] for p,q in combinations(vertices,2)]
            statements.append('(assert (or ' + ' '.join(edges) + '))')
    return '\n'.join(statements)
