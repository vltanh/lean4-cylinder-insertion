"""Exact controls for constructing contacting axes along a tree edge."""
from fractions import Fraction
from itertools import combinations
from math import isqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return (x[1]*y[2] - x[2]*y[1], x[2]*y[0] - x[0]*y[2], x[0]*y[1] - x[1]*y[0])


def scale(k, x):
    return tuple(k*a for a in x)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def rational_root(value):
    value = Fraction(value)
    assert value >= 0
    ans = Fraction(isqrt(value.numerator), isqrt(value.denominator))
    assert ans**2 == value
    return ans


def contacting_child(parent, normal, direction, clearance):
    foot, axis = parent
    assert dot(normal, normal) == dot(direction, direction) == 1
    assert dot(normal, axis) == dot(normal, direction) == 0
    t = clearance + dot(foot, normal)
    child = add(scale(t, normal), scale(rational_root(1 - t*t), cross(direction, normal)))
    assert dot(child, child) == 1 and dot(child, direction) == 0
    return (child, direction)


def distance_squared(first, second):
    p, u = first
    q, v = second
    a = add(p, scale(-1, q))
    n = cross(u, v)
    return Fraction(dot(a, n)**2, dot(n, n)) if any(n) else dot(a, a)


def controls():
    x, y, z = (1,0,0), (0,1,0), (0,0,1)
    poses = [(x,z), (y,x), (z,y)]
    for i, j in ((0,1), (1,2), (2,0)):
        p, v = poses[j]
        assert contacting_child(poses[i], p, v, 1) == poses[j]

    # Expand each line to a parallel doublet. Every inter-class pair is a
    # contact. Test all choices of the parent foot and both child directions.
    doublets = [[(scale(s,p), u) for s in (-1, 1)] for p, u in poses]
    pairs = 0
    for i, j in ((0,1), (1,2), (2,0)):
        for parent in doublets[i]:
            for child, direction in doublets[j]:
                for sign in (1, -1):
                    actual = contacting_child(parent, child, scale(sign, direction), 1)
                    assert actual == (child, scale(sign, direction))
                pairs += 1
    counts = {}
    for first, second in combinations(sum(doublets, []), 2):
        value = distance_squared(first, second)
        counts[value] = counts.get(value, 0) + 1
    assert counts == {1: 12, 4: 3} and pairs == 12

    # An interior parameter with nonzero square root and two genuinely
    # different child lines when its oriented direction is reversed.
    normal, v = scale(-1, x), (0,Fraction(3,5),Fraction(4,5))
    expected = (Fraction(3,5),Fraction(-16,25),Fraction(12,25))
    for sign in (1, -1):
        actual = contacting_child(poses[0], normal, scale(sign, v), Fraction(2,5))
        assert actual[0] == (expected[0], sign*expected[1], sign*expected[2])
        assert distance_squared(poses[0], actual) == Fraction(4,25)
    print("Verified all 15 six-axis distances, 24 oriented child reconstructions, and two interior contacts.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    controls()
