"""Verify the exact sign order, one physical realization, and the bearing relaxation."""
import json
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
Q = Fraction
SUPPORTS = [(1, 0, 104), (0, 1, 104), (2, 1, 224), (1, 2, 224),
            (3, 1, 324), (1, 3, 324), (3, 2, 355), (2, 3, 355),
            (100, 100, 13510)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[(i+1)%3]*b[(i+2)%3] - a[(i+2)%3]*b[(i+1)%3]
                 for i in range(3))


def norm_bounds(v):
    scale = 10**8
    n = isqrt(dot(v, v) * scale**2)
    return Q(n, scale), Q(n+1, scale)


def lower_projection(p, v):
    lo, hi = norm_bounds(p)
    x = dot(p, v)
    return x / (lo if x < 0 else hi)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    data = json.loads((HERE / 'word770.json').read_text())
    rays, feet = data['directions'], data['feet']
    den = data['denominator']
    vertices = range(9)
    g = {(i, j): Q(a, den) for i in vertices for j, a in
         zip((j for j in vertices if i != j), data['bearings'][i])}
    catalogue = HERE.parents[2] / "classification/chirality/mirror-classes.txt"
    masks = list(map(int, catalogue.read_text().split()))
    assert data['class_label'] == 770 and data['pair_mask'] == masks[770] == 42898641680

    def sign(i, j):
        a, b = sorted((i, j))
        return 1-2*((data['pair_mask'] >> (b*(b-1)//2+a)) & 1)

    for i in vertices:
        assert dot(rays[i], feet[i]) == 0
    for i, j in combinations(vertices, 2):
        normal = tuple(sign(i, j)*a for a in cross(rays[i], rays[j]))
        value = lower_projection(feet[i], normal)
        value += lower_projection(feet[j], tuple(-a for a in normal))
        assert value > Q(3, 25) * norm_bounds(normal)[1]
        x, y = abs(g[i, j]), abs(g[j, i])
        assert all(k*x + l*y <= r for k, l, r in SUPPORTS)

    word = 0
    triples = sorted(combinations(vertices, 3), key=lambda t: sum(1 << i for i in t))
    for index, (i, j, k) in enumerate(triples):
        det = dot(rays[i], cross(rays[j], rays[k]))
        assert det
        word |= (det < 0) << index
        angles = []
        for a, b, c in [(i, j, k), (j, k, i), (k, i, j)]:
            offset = 180 * (int(sign(a, c) < 0) - int(sign(a, b) < 0))
            gap = (g[a, c] - g[a, b] + offset) % 360
            assert 0 < gap < 360 and gap != 180
            assert (gap < 180) == (det > 0)
            angles.append(min(gap, 360-gap))
        assert sum(angles) > 180
        assert all(sum(angles) - 2*x < 180 for x in angles)
    assert word == int(data['determinant_word']) == 18002308493457950192932876
    print('Verified 36 physical clearances > 3/25, 84 triple signs, and 72 signed bearings.')


if __name__ == '__main__':
    main()
