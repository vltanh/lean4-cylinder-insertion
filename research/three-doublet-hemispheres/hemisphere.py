"""Couple transverse ray positions through a uniform random hemisphere cut."""
from functools import lru_cache
from itertools import combinations

from star import frame


@lru_cache(maxsize=10000)
def hemisphere(n, mask):
    edges = list(combinations(range(n), 2))
    index = {edge: i for i, edge in enumerate(edges)}
    # Only determinant signs influence the ray order. Dummy singleton labels
    # select the common ordering routine without imposing a distance constraint.
    _, orders = frame('3' * n + '-' + '0' * len(edges), mask)
    width = n - 1
    local = []
    for i, order in enumerate(orders):
        rays = []
        for j, (ray, orientation) in order.items():
            edge = tuple(sorted((i, j)))
            # Convert the outgoing orientation at i to increasing edge order.
            sign = orientation * (1 if i < j else -1)
            rays.append((index[edge], ray + (width if sign < 0 else 0)))

        # When the cut angle minus 90 degrees lies just after ray k, the
        # positive normals are the next 'width' rays in the circular order.
        sectors = {}
        for k in range(2 * width):
            positive = sum(1 << e for e, ray in rays
                           if (ray - k - 1) % (2 * width) < width)
            sectors[positive] = k % width
        local.append((sum(1 << e for e, _ in rays), sectors))

    # Join the local sign lists on their shared edges. Fix edge zero on
    # the negative side since h and -h specify the same gap at every star.
    patterns = [(0, [])]
    assigned = 0
    for incident, sectors in local:
        overlap = incident & assigned
        patterns = [(m | v, gaps + [k])
                    for m, gaps in patterns
                    for v, k in sectors.items()
                    if not ((m ^ v) & overlap) and not (v & 1)]
        assigned |= incident

    def sign(m, i, j):
        return 1 if m & (1 << index[i, j]) else -1

    def rank_two(m):
        for a, b, c, d in combinations(range(n), 4):
            x = sign(m, a, b) * sign(m, c, d)
            y = -sign(m, a, c) * sign(m, b, d)
            z = sign(m, a, d) * sign(m, b, c)
            if x == y == z:
                return False
        return True

    gaps = [row for m, row in patterns if rank_two(m)]
    weights = [f'wm{i}' for i in range(len(gaps))]
    constraints = []
    for w in weights:
        constraints.extend((f'(declare-const {w} Real)', f'(assert (>= {w} 0))'))

    def total(terms):
        if not terms: return '0'
        if len(terms) == 1: return terms[0]
        return '(+ ' + ' '.join(terms) + ')'

    for i in range(n):
        for k in range(width):
            group = [w for w, row in zip(weights, gaps) if row[i] == k]
            constraints.append(f'(assert (= (- z{i}_{k+1} z{i}_{k}) {total(group)}))')
    return '\n'.join(constraints)
