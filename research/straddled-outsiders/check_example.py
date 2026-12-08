"""Verify the five-line example and the branches of its three outsiders."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[(i+1) % 3]*b[(i+2) % 3] - a[(i+2) % 3]*b[(i+1) % 3] for i in range(3))


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def frame(q):
    w, x, y, z = q
    norm = dot(q, q)
    foot = (2*(x*y-w*z), norm-2*(x*x+z*z), 2*(y*z+w*x))
    direction = (2*(x*z+w*y), 2*(y*z-w*x), norm-2*(x*x+y*y))
    return tuple(Fraction(a, norm) for a in foot), tuple(Fraction(a, norm) for a in direction)


def check():
    data = json.loads(Path(__file__).with_name('three-outsiders.json').read_text())
    lines = [frame(q) for q in data]
    assert len(lines) == 5
    for foot, axis in lines:
        assert dot(foot, foot) == dot(axis, axis) == 1 and dot(foot, axis) == 0
    for i, j in combinations(range(5), 2):
        p, u = lines[i]
        q, v = lines[j]
        delta = subtract(p, q)
        n = cross(u, v)
        if (i, j) == (0, 1):
            assert u == v
            distance_squared = dot(delta, delta)
        else:
            assert dot(n, n) > 0
            distance_squared = dot(delta, n)**2/dot(n, n)
        assert distance_squared > Fraction(799, 1000)**2
    p, z = lines[0]
    q = lines[1][0]
    for foot, axis in lines[2:]:
        n = cross(z, axis)
        if dot(subtract(p, q), n) < 0:
            axis = tuple(-a for a in axis)
            n = cross(z, axis)
        assert dot(q, n) < dot(foot, n) < dot(p, n)
        assert dot(foot, cross(n, axis)) > 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    check()
    print('Three same-branch outsiders and all ten distances strictly above 0.799.')
