"""Verify a weighted projection contradiction throughout a closed direction neighborhood."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from verify import SCALE, cross, dot, frame, norm_bounds


def check(frames, weights, radius, clearance):
    edges = list(combinations(range(len(frames)), 2))
    if len(weights) != len(edges) or any(type(weight) is not int or weight < 0 for weight in weights):
        raise ValueError('Expected one nonnegative integer weight per edge')
    if not 0 < clearance <= 2 or not 0 <= radius <= 2:
        raise ValueError('Invalid clearance or direction radius')

    forces = [[Fraction(0)] * 3 for _ in frames]
    weighted_norms = 0
    for (i, j), weight in zip(edges, weights):
        if not weight:
            continue
        p, u = frames[i]
        q, v = frames[j]
        w = cross(u, v)
        projection = dot(tuple(a - b for a, b in zip(p, q)), w)
        if not projection:
            raise ValueError(f'Undefined reference crossing sign for pair {i}, {j}')
        sign = 1 if projection > 0 else -1
        weighted_norms += weight * norm_bounds(w)[0]
        for k, component in enumerate(w):
            forces[i][k] += weight * sign * component
            forces[j][k] -= weight * sign * component

    upper = sum(norm_bounds(force)[1] for force in forces)
    loss = (4 + 2 * clearance) * radius * sum(weights)
    margin = (clearance * weighted_norms - upper) / SCALE - loss
    if margin <= 0:
        raise ValueError('The weighted bounds do not contradict the required clearance')
    return margin


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    witness = json.loads((here / 'nine.json').read_text())
    data = json.loads((here / 'dual_weights.json').read_text())
    clearance = Fraction(*data['clearance'])
    margin = check([frame(q) for q in witness['quaternions']], data['weights'], Fraction(*data['radius']), clearance)
    print(f'Weighted contradiction at clearance {clearance} with strict margin {margin}.')
