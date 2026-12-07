"""Spherical hull area required by normalized homogeneous parallel pairs."""
from itertools import combinations, permutations


def normalized_pairs(shape):
    kinds, codes = shape.split('-')
    n = len(kinds)
    if (sum(1 + (t != '3') for t in kinds) != 9 or set(kinds) - set('0123')
            or len(codes) != n * (n - 1) // 2 or set(codes) - set('012345')):
        raise ValueError('Expected a grouped nine-axis shape')
    straddles = set()
    for (i, j), code in zip(combinations(range(n), 2), map(int, codes)):
        role = code // 2
        if role:
            outer = (i, j)[role - 1]
            if kinds[outer] == '3':
                raise ValueError('A singleton may not straddle')
            straddles.add(outer)
    return [i for i, typ in enumerate(kinds) if typ == '0' and i not in straddles]


def constraints(shape, word):
    """Return necessary area cuts after normalizing the indicated pairs to 45 degrees."""
    from star import frame
    n = len(shape.split('-')[0])
    paired = normalized_pairs(shape)
    if not paired:
        return ''
    _, orders = frame(shape, word)
    triples = sorted(combinations(range(n), 3), key=lambda t: sum(1 << j for j in t))
    index = {tri: bit for bit, tri in enumerate(triples)}
    if not 0 <= word < 1 << len(index):
        raise ValueError('Invalid determinant word')

    def chi(i, j, k, flip):
        parity = (i > j) ^ (i > k) ^ (j > k)
        bit = word >> index[tuple(sorted((i, j, k)))]
        return 1 - 2 * ((bit ^ parity ^ (flip >> i) ^ (flip >> j) ^ (flip >> k)) & 1)

    def area(groups, flip):
        successor = {i: j for i, j in permutations(groups, 2)
                     if all(chi(i, j, k, flip) > 0 for k in groups if k != i and k != j)}
        if not successor:
            return None
        if len(successor) < 3 or set(successor) != set(successor.values()):
            raise ValueError('Invalid spherical hull cycle')
        before = {j: i for i, j in successor.items()}
        angles = []
        for i in sorted(successor):
            j, k = before[i], successor[i]
            a, sa = orders[i][j]
            b, sb = orders[i][k]
            low, high = sorted((a, b))
            arc = f'(- z{i}_{high} z{i}_{low})'
            if (sa != sb) ^ (((flip >> j) ^ (flip >> k)) & 1):
                arc = f'(- 180 {arc})'
            angles.append(arc)
        return '(- (+ ' + ' '.join(angles) + f') {180 * (len(angles) - 2)})'

    charts = 0
    output = []
    for flip in range(1 << (n - 1)):
        hull = area(tuple(range(n)), flip)
        if hull is None:
            continue
        charts += 1
        limit = 224 if len(paired) >= 3 else 149
        output.append(f'(assert (> (* 10 {hull}) {limit}))')
        if len(paired) == 3 and n == 6:
            for omit in range(n):
                smaller = area(tuple(g for g in range(n) if g != omit), flip)
                if smaller is None:
                    raise ValueError('A subset of an open hemisphere lost its hull')
                output.append(f'(assert (> (+ (* 30 {hull}) (* 10 {smaller})) 896))')
    if charts != 1 + n * (n - 1) // 2:
        raise ValueError('Unexpected number of hemispherical orientations')
    return '\n'.join(output)


def check_constants():
    """Verify the rational clearance and the strict margins used by the cuts."""
    from fractions import Fraction as F
    from split_graph import sb
    alpha = F(2249, 50)
    if 2 * sb(alpha / 2)[1] >= F(7653, 10000):
        raise ValueError('The auxiliary angular gap does not exceed 44.98 degrees')
    for area, winding in ((F(149, 10), 3), (F(112, 5), 2)):
        if 2 * (alpha - area) <= 45 or winding * area >= 9 * alpha - 360:
            raise ValueError('Insufficient consecutive-pair margin')
    cutoff = F(299, 10)
    if 3 * (alpha - cutoff) <= 45 or 3 * cutoff <= F(448, 5):
        raise ValueError('Insufficient retracing margin')
    if 2 * F(112, 5) + 9 * alpha - 360 <= F(448, 5):
        raise ValueError('Insufficient five-group hull margin')


if __name__ == '__main__':
    from pathlib import Path
    import sys
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / 'reflected-doublet-cells'))
    check_constants()
    print('Verified normalized-pair hull constants.')
