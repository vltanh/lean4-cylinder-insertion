"""Certify the eight-cylinder witness in exact rational arithmetic (Python 3)."""

from fractions import Fraction
from itertools import combinations


# Coordinates (w,x,y,z); common scalar multiples represent the same rotation.
SEEDS = (
    (100000000, 50745414, -49193607, 24963500),
    (18228305, -23605213, -5534999, 100000000),
)
RADIUS = Fraction(70667445568, 100000000000)


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def cross(u, v):
    x, y, z = u
    a, b, c = v
    return (y*c - z*b, z*a - x*c, x*b - y*a)


def frame(q):
    a, b, c, d = q
    norm_sq = dot(q, q)
    foot = (a*a+b*b-c*c-d*d, 2*(b*c+a*d), 2*(b*d-a*c))
    direction = (2*(b*c-a*d), a*a-b*b+c*c-d*d, 2*(c*d+a*b))
    return tuple(tuple(Fraction(x, norm_sq) for x in vec)
                 for vec in (foot, direction))


def turn(v):
    x, y, z = v
    return (-y, x, -z)


def orbit(q):
    p, v = frame(q)
    for _ in range(4):
        yield p, v
        p, v = turn(p), turn(v)


def check():
    lines = [line for seed in SEEDS for line in orbit(seed)]
    witness_radius = RADIUS + Fraction(1, 10**12)
    threshold = 2*witness_radius/(1+witness_radius)
    for foot, direction in lines:
        assert dot(foot, foot) == dot(direction, direction) == 1
        assert dot(foot, direction) == 0
    distances = []
    for i, j in combinations(range(8), 2):
        p, u = lines[i]
        q, v = lines[j]
        n = cross(u, v)
        den = dot(n, n)
        assert den > 0
        num = dot(tuple(a-b for a, b in zip(p, q)), n)**2
        assert num > threshold**2 * den, (i, j)
        distances.append((num/den, i, j))
    minimum, i, j = min(distances)
    print(f"Verified {len(distances)} pair distances; R_8 > {RADIUS}.")
    print(f"Minimum squared axis distance is {minimum} (pair {i}, {j}).")


if __name__ == '__main__':
    check()
