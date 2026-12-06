"""Verify the clearance of rational tangent lines encoded by integer quaternions."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from math import isqrt
from pathlib import Path


SCALE = 10**9


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def norm_bounds(vector):
    squared = dot(vector, vector)
    lower = isqrt((squared.numerator * SCALE**2) // squared.denominator)
    return lower, lower + 1


def frame(quaternion):
    if len(quaternion) != 4 or any(type(q) is not int for q in quaternion):
        raise ValueError('Expected an integer quaternion')
    a, b, c, d = quaternion
    scale = dot(quaternion, quaternion)
    if not scale:
        raise ValueError('Expected a nonzero quaternion')
    # The second and third columns of the associated rotation.
    foot = (2 * (b * c - a * d), a * a - b * b + c * c - d * d, 2 * (c * d + a * b))
    direction = (2 * (b * d + a * c), 2 * (c * d - a * b), a * a - b * b - c * c + d * d)
    p = tuple(Fraction(value, scale) for value in foot)
    u = tuple(Fraction(value, scale) for value in direction)
    if dot(p, p) != 1 or dot(u, u) != 1 or dot(p, u) != 0:
        raise ValueError('The reconstructed axis is not tangent to the unit sphere')
    return p, u


def squared_distance(first, second):
    p, u = first
    q, v = second
    delta = tuple(a - b for a, b in zip(p, q))
    normal = cross(u, v)
    norm = dot(normal, normal)
    if norm:
        return dot(delta, normal) ** 2 / norm
    return dot(delta, delta)


def verify(path):
    data = json.loads(path.read_text())
    frames = [frame(q) for q in data['quaternions']]
    if len(frames) != 9:
        raise ValueError('Expected nine tangent axes')
    clearance = Fraction(*data['clearance'])
    if not 0 < clearance < 2:
        raise ValueError('Clearance must be between zero and two')
    minimum = min(squared_distance(a, b) for a, b in combinations(frames, 2))
    if minimum <= clearance ** 2:
        raise ValueError(f'Minimum squared distance does not exceed {clearance ** 2}')
    print(f'Verified clearance > {clearance} and cylinder radius > {clearance / (2 - clearance)}')

    # The eight-ring squared clearance is 2 - sqrt(2).
    complement = 2 - minimum
    if complement <= 0 or complement ** 2 <= 2:
        print('The packing meets the eight-ring clearance.')
    else:
        print('The packing falls below the eight-ring clearance.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness', type=Path, nargs='?', default=Path(__file__).with_name('nine.json'))
    verify(parser.parse_args().witness)
