"""Generate spherical-area cuts for the existing folded-angle coordinates."""
import argparse
from functools import cmp_to_key, lru_cache
from itertools import combinations, permutations


def area_constraints(shape, word):
    """Return SMT-LIB assertions to append to a full nine-axis angular model."""
    types = shape.split('-')[0]
    if any(t not in '0123' for t in types):
        raise ValueError('unknown group type')
    counts = [1 if t == '3' else 2 for t in types]
    if sum(counts) != 9:
        raise ValueError('the area bound uses all nine axes')
    n = len(counts)
    triples = sorted(combinations(range(n), 3), key=lambda t: sum(1 << i for i in t))
    if not 0 <= word < (1 << len(triples)):
        raise ValueError('invalid determinant word')
    index = {t: k for k, t in enumerate(triples)}

    def negative(i, j, k, switches=0):
        parity = (i > j) ^ (i > k) ^ (j > k)
        return ((word >> index[tuple(sorted((i, j, k)))]) ^ parity
                ^ (switches >> i) ^ (switches >> j) ^ (switches >> k)) & 1

    orders = []
    for i in range(n):
        others = [j for j in range(n) if j != i]
        first = others[0]

        def orientation(j, k):
            flip = negative(i, j, k) ^ (i > j) ^ (i > k)
            return -1 if flip else 1

        ray_sign = {j: 1 if j == first else orientation(first, j) for j in others}

        def compare(j, k):
            return 0 if j == k else -ray_sign[j] * ray_sign[k] * orientation(j, k)

        ordered = [first] + sorted(others[1:], key=cmp_to_key(compare))
        # The model coordinates use the common normal with the lower index first.
        # For interior angles we need the outgoing normal u_i cross u_j.
        orders.append({j: (k, ray_sign[j] * (1 if i < j else -1))
                       for k, j in enumerate(ordered)})

    assertions = []
    chart_count = 0
    for switches in range(1 << (n - 1)):
        @lru_cache(None)
        def hull_area(subset):
            if len(subset) < 3:
                return '0'
            successor = {i: j for i, j in permutations(subset, 2)
                         if all(not negative(i, j, k, switches)
                                for k in subset if k not in (i, j))}
            if not successor:
                return None
            if len(successor) < 3 or set(successor) != set(successor.values()):
                raise ValueError('invalid supporting-edge cycle')
            predecessor = {j: i for i, j in successor.items()}
            angles = []
            for i in sorted(successor):
                j, k = predecessor[i], successor[i]
                a, sa = orders[i][j]
                b, sb = orders[i][k]
                lo, hi = sorted((a, b))
                arc = f'(- z{i}_{hi} z{i}_{lo})'
                if (sa != sb) ^ bool(((switches >> j) ^ (switches >> k)) & 1):
                    arc = f'(- 180 {arc})'
                angles.append(arc)
            return '(- (+ ' + ' '.join(angles) + f') {180 * (len(angles) - 2)})'

        if hull_area(tuple(range(n))) is None:
            continue
        chart_count += 1
        areas = {k: set() for k in range(6, 10)}
        for size in range(1, n + 1):
            for subset in combinations(range(n), size):
                capacity = sum(counts[i] for i in subset)
                for k in range(max(6, size), min(9, capacity) + 1):
                    areas[k].add(hull_area(subset))
        variables = []
        for k, expressions in areas.items():
            v = f'area{switches}_{k}'
            variables.append(v)
            assertions.append(f'(declare-const {v} Real)')
            assertions.extend(f'(assert (<= {v} {area}))' for area in sorted(expressions))
        assertions.append('(assert (> (+ ' + ' '.join(variables) + ') 44))')
    # The n great circles for the direction halfspace tests are simple.
    if chart_count != 1 + n * (n - 1) // 2:
        raise ValueError('unexpected number of hemispherical reorientations')
    return '\n'.join(assertions)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('types', help='3 for each singleton, 0/1/2 for a doublet')
    parser.add_argument('word', type=int, help='negative triple bits in subset-mask order')
    args = parser.parse_args()
    print(area_constraints(args.types, args.word))
