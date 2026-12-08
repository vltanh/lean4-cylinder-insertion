"""Verify eight tangent lines in six directions as a positive control for the shared-star model."""
from fractions import Fraction
from itertools import combinations
from math import atan2, degrees, floor, sqrt


# A quaternion gives a frame whose first column is the foot and third is the direction.
# The optional rational half-angle parameter rotates a second foot in the same transverse plane.
DATA = (
    ((702269, -396871, 155995, 570068), Fraction(-10345, 8036)),
    ((673994, -311047, -462070, -485257), Fraction(-58252, 8991)),
    ((-316846, 48987, -477732, 817913), None),
    ((27422, 231612, -420706, 876704), None),
    ((691059, -527353, 489319, -70024), None),
    ((285706, 660415, 390431, 574271), None),
)


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def cross(v, w):
    return tuple(v[(i+1)%3]*w[(i+2)%3] - v[(i+2)%3]*w[(i+1)%3] for i in range(3))


def subtract(v, w):
    return tuple(x-y for x, y in zip(v, w))


def frame(q):
    a, b, c, d = q
    norm = dot(q, q)
    p = (a*a+b*b-c*c-d*d, 2*(b*c+a*d), 2*(b*d-a*c))
    u = (2*(a*c+b*d), 2*(c*d-a*b), a*a-b*b-c*c+d*d)
    return tuple(Fraction(t, norm) for t in p), tuple(Fraction(t, norm) for t in u)


def poses():
    directions = []
    feet = []
    for q, t in DATA:
        p, u = frame(q)
        directions.append(u)
        group = [p]
        if t is not None:
            v = cross(u, p)
            group.append(tuple(((1-t*t)*x+2*t*y)/(1+t*t) for x, y in zip(p, v)))
        for foot in group:
            if dot(foot, foot) != 1 or dot(u, u) != 1 or dot(foot, u) != 0:
                raise ValueError("Invalid rational tangent frame")
        feet.append(group)
    return directions, feet


def check(count):
    directions, feet = poses()
    directions, feet = directions[:count], feet[:count]
    triples = sorted(combinations(range(count), 3), key=lambda triple: sum(1 << i for i in triple))
    word = 0
    for bit, (i, j, k) in enumerate(triples):
        det = dot(directions[i], cross(directions[j], directions[k]))
        if not det:
            raise ValueError("Degenerate direction triple")
        word |= int(det < 0) << bit

    types = [3 if len(group) == 1 else 0 for group in feet]
    minimum = Fraction(4)
    for group in feet:
        for p, q in combinations(group, 2):
            delta = subtract(p, q)
            minimum = min(minimum, dot(delta, delta))
    roles = {}
    digits = []
    for i, j in combinations(range(count), 2):
        n = cross(directions[i], directions[j])
        signs = []
        for p in feet[i]:
            signs.append([])
            for q in feet[j]:
                numerator = dot(subtract(p, q), n)
                minimum = min(minimum, numerator**2 / dot(n, n))
                signs[-1].append(int(numerator < 0))
        x = len(feet[i]) == 2 and signs[0][0] != signs[1][0]
        y = len(feet[j]) == 2 and signs[0][0] != signs[0][1]
        if x and y:
            raise ValueError("Both groups straddle the other")
        roles[i,j] = roles[j,i] = i if x else j if y else -1
        if x:
            types[i], types[j] = max(types[i], 1), max(types[j], 2)
        if y:
            types[j], types[i] = max(types[j], 1), max(types[i], 2)
        digits.append((2 if x else 4 if y else 0) + signs[0][0])
    if minimum <= Fraction(76596, 100000)**2:
        raise ValueError("Failed the strict clearance 0.76596")
    shape = ''.join(map(str, types)) + '-' + ''.join(map(str, digits))
    return shape, word, roles, types


def sample_boxes(count):
    # These floating coordinates propose grid boxes for checking a feasible input.
    # The classification and clearance above are exact.
    shape, word, roles, types = check(count)
    directions, feet = poses()
    rays, phases = [], []
    for i, u in enumerate(directions[:count]):
        others = [j for j in range(count) if j != i]
        def priority(j):
            if roles[i,j] == j:
                return -1000, j
            if roles[i,j] == i:
                return -500, j
            return -(45, 99, 152, 0)[types[j]], j
        reference = min(others, key=priority)
        v = directions[reference]
        first = tuple(x - dot(v, u)*y for x, y in zip(v, u))
        second = cross(u, first)
        def angle(w):
            return degrees(atan2(float(dot(w, second)), float(dot(w, first))))
        rays.extend(0 if j == reference else floor(64*(angle(directions[j])%180))
                    for j in others)
        phases.extend(floor(64*(angle(cross(p, u))%360)) for p in feet[i])
    return shape, word, rays+phases


if __name__ == "__main__":
    for count in (5,6):
        shape, word, _, _ = check(count)
        print(shape, word, "strict clearance > 0.76596")
