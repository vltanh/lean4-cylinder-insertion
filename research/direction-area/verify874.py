"""Exact replay of the class-874 angular relaxation and its side-order failure."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
import json
from math import factorial
from pathlib import Path


def sine_bounds(degrees):
    if degrees < 0:
        low, high = sine_bounds(-degrees)
        return -high, -low
    assert 0 <= degrees <= 90
    # Sine is monotone up to pi/2. At the possible upper endpoint above true
    # pi/2, use the global Lipschitz bound for the entire pi uncertainty.
    lo = degrees * F(314159, 100000) / 180
    hi = degrees * F(355, 113) / 180
    lower = sum((-1)**k * lo**(2*k+1) / factorial(2*k+1) for k in range(8))
    upper = lower + lo**17 / factorial(17) + hi - lo
    return lower, upper


def verify(record):
    scale = record['scale']
    rays = [[F(x, scale) for x in row] for row in record['rays']]
    feet = [F(x, scale) for x in record['feet']]
    matching = record['matching']
    assert len(rays) == len(feet) == 9 and sorted(matching) == list(range(9))
    assert all(i != j for i, j in enumerate(matching))
    assert all(len(row) == 8 and 0 == row[0] and row[-1] < 180
               and all(x < y for x, y in zip(row, row[1:])) for row in rays)
    assert all(0 <= a < 360 for a in feet)

    def normal(i, j):
        # For word zero the increasing-index pair normals occur in increasing
        # neighbor order in the selected first semicircle at every vertex.
        return rays[i][j - (j > i)]

    def angle(i, j, k, switch=0):
        gap = abs(normal(i, j) - normal(i, k))
        flip = (i > j) ^ (i > k) ^ bool(((switch >> j) ^ (switch >> k)) & 1)
        return 180 - gap if flip else gap

    for t in combinations(range(9), 3):
        a = [angle(i, *[j for j in t if j != i]) for i in t]
        assert sum(a) > 180
        assert all(sum(a) - 2*x < 180 for x in a)

    minimum = F(2)
    maximum_image = F(0)
    for i, j in combinations(range(9), 2):
        endpoints = []
        for u, v in ((i, j), (j, i)):
            gap = abs(feet[u] - normal(u, v)) % 360
            endpoints.append(sine_bounds(90 - min(gap, 360-gap)))
        (li, hi), (lj, hj) = endpoints
        # The only negative pairs in the canonical mask are within {6,7,8}.
        lower = lj-hi if i >= 6 else li-hj
        minimum = min(minimum, lower)
        if matching[i] == j or matching[j] == i:
            maximum_image = max(maximum_image, abs(li+lj), abs(hi+hj))
    assert minimum > F(766, 1000) and maximum_image < F(153, 200)
    # 2-sqrt(2) < (766/1000)^2 by a rational comparison.
    assert (2 - F(766, 1000)**2)**2 < 2

    charts = 0
    least_sum = F(720)
    for switch in range(256):
        def negative(i, j, k):
            return ((i > j) ^ (i > k) ^ (j > k)
                    ^ bool(((switch >> i) ^ (switch >> j) ^ (switch >> k)) & 1))

        @cache
        def area(subset):
            boundary = {(i, j) for i, j in permutations(subset, 2)
                        if all(not negative(i, j, k) for k in subset if k not in (i, j))}
            if not boundary:
                return None
            successor = dict(boundary)
            previous = {j: i for i, j in boundary}
            assert len(boundary) == len(successor) and set(successor) == set(previous)
            return sum(angle(i, previous[i], successor[i], switch) for i in successor) - 180*(len(successor)-2)

        if area(tuple(range(9))) is None:
            continue
        charts += 1
        score = sum(min(area(t) for t in combinations(range(9), k)) for k in range(6, 10))
        least_sum = min(least_sum, score)
    assert charts == 37 and least_sum > 45

    # In each triangle, opposite side and angle order agree. These comparisons
    # force s01 < s12 < s15 < s01. Each inequality uses a different triangle.
    for a, b, c in [(2, 0, 1), (5, 2, 1), (0, 5, 1)]:
        assert angle(a, b, c) < angle(b, a, c)
    print('All 36 signed sine differences exceed 0.766.')
    print('All matched reflected separations are below 0.765.')
    print('Smallest of 37 hull-area sums, in degrees:', least_sum)
    print('Inconsistent side ordering: s01 < s12 < s15 < s01.')


if __name__ == '__main__':
    verify(json.loads(Path(__file__).with_name('874_angles.json').read_text()))
