"""Rational five-line control for three splitters of one parallel pair."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json
from restrictions import canonical


def cs(k):
    t = F(k, 1000)
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def cross(v, w):
    return tuple(v[(i+1)%3]*w[(i+2)%3]-v[(i+2)%3]*w[(i+1)%3] for i in range(3))


def poses():
    z = (0, 0, 1)
    pairs = [((0, 1, 0), z), ((0, -1, 0), z)]
    for phi, theta, bearing in [(-273, -1020, -1000), (273, 238, -1000), (260, 260, 1012)]:
        co, si = cs(phi)
        normal = (si, co, 0)
        azimuth = (co, -si, 0)
        co, si = cs(theta)
        u = tuple(co*x + si*y for x, y in zip(azimuth, z))
        co, si = cs(bearing)
        p = tuple(co*x + si*y for x, y in zip(normal, cross(normal, u)))
        pairs.append((p, u))
    return pairs


def run():
    lines = poses()
    groups = [(0, 1), (2,), (3,), (4,)]
    u = [lines[group[0]][1] for group in groups]
    edges = {}
    for p, axis in lines:
        assert dot(p, p) == dot(axis, axis) == 1 and dot(p, axis) == 0
    for i, j in combinations(range(5), 2):
        p, a = lines[i]
        q, b = lines[j]
        sep = tuple(x-y for x, y in zip(p, q))
        n = cross(a, b)
        if (i, j) == (0, 1):
            assert dot(n, n) == 0 and dot(sep, sep) == 4
        else:
            B = dot(sep, n)
            assert dot(n, n) > 0
            assert B**2 > F(4, 5)**2 * dot(n, n)
            edges[i, j] = int(B < 0)
    flip = []
    for i in range(4):
        a, b, c = [v for j, v in enumerate(u) if i != j]
        minor = dot(a, cross(b, c))
        assert minor
        flip.append((i % 2)^int(minor < 0))
    digits = []
    for i, j in combinations(range(4), 2):
        a, b = groups[i][0], groups[j][0]
        bit = edges[a, b]
        if i == 0:
            assert edges[1, b] != bit
        digits.append(str((2 if i == 0 else 0) + (bit ^ flip[i] ^ flip[j])))
    name = canonical('1333-' + ''.join(digits))
    kernels = json.loads(Path(__file__).with_name('kernels.json').read_text())
    assert name not in kernels
    print('Five rational axes exceed clearance 4/5 in the positive-circuit pattern', name)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    run()
