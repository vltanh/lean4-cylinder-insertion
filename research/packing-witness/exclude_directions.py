"""Check a closed direction neighborhood by exhausting compatible foot intervals."""

from bisect import bisect_right
from fractions import Fraction
from itertools import combinations
import json
from math import ceil, isqrt, lcm
from pathlib import Path

from verify import cross, dot, frame

SCALE = 10**9
SUBDIVISIONS = 64
RADIUS = Fraction(1, 10000)
CLEARANCE = Fraction(153, 200)


def norm_bounds(vector):
    squared = dot(vector, vector)
    lower = isqrt((squared.numerator * SCALE**2) // squared.denominator)
    return lower, lower + 1


def projection_intervals(a, b, subdivisions, norm_upper):
    """Enclose scaled projections on each closed subarc of the foot circle."""
    denominator = lcm(a.denominator, b.denominator)
    a, b = int(a * denominator), int(b * denominator)
    result = []
    for p, q in ((a, b), (b, -a), (-a, -b), (-b, a)):
        lower, upper, derivative = [], [], []
        for t in range(subdivisions + 1):
            cosine = subdivisions**2 - t**2
            sine = 2 * subdivisions * t
            numerator = SCALE * (p * cosine + q * sine)
            divisor = denominator * (subdivisions**2 + t**2)
            lower.append(numerator // divisor)
            upper.append(-(-numerator // divisor))
            derivative.append(q * cosine - p * sine)
        for k in range(subdivisions):
            lo = min(lower[k], lower[k + 1])
            hi = max(upper[k], upper[k + 1])
            if derivative[k] < 0 < derivative[k + 1]:
                lo = -norm_upper
            if derivative[k] > 0 > derivative[k + 1]:
                hi = norm_upper
            result.append((lo, hi))
    return result


def ordered_prefixes(values):
    """Index the subarcs whose endpoint bounds do not exceed a chosen value."""
    order = sorted(range(len(values)), key=values.__getitem__)
    bits = 0
    prefixes = [bits]
    for index in order:
        bits |= 1 << index
        prefixes.append(bits)
    return [values[index] for index in order], prefixes


def compatible_intervals(source, target, cutoff):
    low_values, low_prefixes = ordered_prefixes([lo for lo, _ in target])
    high_values, high_prefixes = ordered_prefixes([-hi for _, hi in target])
    return [
        low_prefixes[bisect_right(low_values, hi - cutoff)] |
        high_prefixes[bisect_right(high_values, -lo - cutoff)]
        for lo, hi in source
    ]


def compatible_graph(frames, subdivisions, radius, clearance):
    graph = [[None] * len(frames) for _ in frames]
    for i, j in combinations(range(len(frames)), 2):
        p, u = frames[i]
        q, v = frames[j]
        normal = cross(u, v)
        lower, upper = norm_bounds(normal)
        norm_lower = Fraction(lower, SCALE)
        if norm_lower <= 2 * radius:
            raise ValueError(f'Direction balls can meet on pair {i}, {j}')
        loss = 2 * radius + 4 * radius / (norm_lower - 2 * radius)
        cutoff = ceil(max(0, clearance - loss) * lower)
        first = projection_intervals(dot(p, normal), dot(cross(u, p), normal), subdivisions, upper)
        second = projection_intervals(dot(q, normal), dot(cross(v, q), normal), subdivisions, upper)
        graph[i][j] = compatible_intervals(first, second, cutoff)
        graph[j][i] = compatible_intervals(second, first, cutoff)
    return graph


def has_clique(graph, slot_count):
    """Search for a clique with one subarc from each direction class."""
    def visit(groups, available):
        if not groups:
            return True
        pivot = min(groups, key=lambda i: available[i].bit_count())
        remaining = tuple(i for i in groups if i != pivot)
        choices = available[pivot]
        while choices:
            slot = choices & -choices
            choices ^= slot
            index = slot.bit_length() - 1
            reduced = available.copy()
            for other in remaining:
                reduced[other] &= graph[pivot][other][index]
                if not reduced[other]:
                    break
            else:
                if visit(remaining, reduced):
                    return True
        return False

    return visit(tuple(range(len(graph))), [(1 << slot_count) - 1] * len(graph))


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('nine.json').read_text())
    frames = [frame(q) for q in data['quaternions']]
    if len(frames) != 9:
        raise ValueError('Expected nine reference frames')
    graph = compatible_graph(frames, SUBDIVISIONS, RADIUS, CLEARANCE)
    if has_clique(graph, 4 * SUBDIVISIONS):
        raise ValueError('The relaxed direction-box cover contains a surviving choice')
    print(f'Excluded the direction neighborhood of radius {RADIUS} at clearance {CLEARANCE}.')
