"""Certify seven simultaneous contacts with an eighth anchor at the target radius."""
from fractions import Fraction as Q
from itertools import combinations
from path_control import I, circle, cross, dot, root

# Rational half-angle parameters of the seven neighbors of the fixed anchor.
PARAMETERS = (
    (2010380970, 4530109534), (-958584704, 1303212195),
    (-794341126, -808911301), (-1223111205, -1050759381),
    (992440107, 19771429), (-17069863238, -2248217052),
    (-1577228785, 2060014238),
)


def interval_sqrt(value):
    return I(root(value.lo).lo, root(value.hi).hi)


def check():
    radius = interval_sqrt(2-root(Q(2)))
    poses = []
    for normal_angle, bearing in PARAMETERS:
        c, s = circle(normal_angle)
        a, b = circle(bearing)
        assert b != 0
        t = c+radius
        transverse = interval_sqrt(1-t*t)
        p = (t*c-transverse*a*s, t*s+transverse*a*c, transverse*b)
        u = (b*s, -b*c, a)
        poses.append((p, u))
    lower = Q(782, 1000)
    for (p, u), (q, v) in combinations(poses, 2):
        normal = cross(u, v)
        length_squared = dot(normal, normal)
        assert length_squared > 0
        gap = dot(tuple(x-y for x, y in zip(p, q)), normal)
        assert (gap*gap - lower**2*length_squared).lo > 0
    print("Seven exact target contacts, with all 21 neighbor distances strictly above 391/500.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    check()
