"""Exact four-axis control for the minimum enclosing cap."""
from fractions import Fraction as F
from itertools import combinations

QUATERNIONS = [
    (1506518, 4281391, 726267, 8881026),
    (-942549, 1269590, 4152820, 8958450),
    (8881026, 726267, -4281391, -1506519),
    (8958450, 4152820, -1269590, 942549),
]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))


def frame(q):
    w, x, y, z = q
    n = dot(q, q)
    # Third and first rotation columns, respectively.
    p = (2*(x*z+w*y), 2*(y*z-w*x), n-2*(x*x+y*y))
    u = (n-2*(y*y+z*z), 2*(x*y+w*z), 2*(x*z-w*y))
    return tuple(F(i,n) for i in p), tuple(F(i,n) for i in u)


def main():
    poses = [frame(q) for q in QUATERNIONS]
    threshold = F(76538, 100000)
    assert (2-threshold**2)**2 < 2
    for p,u in poses:
        assert dot(p,p) == dot(u,u) == 1 and dot(p,u) == 0
        assert p[2] > F(62284, 100000)
    for (p,u),(q,v) in combinations(poses, 2):
        normal = cross(u,v)
        length = dot(normal,normal)
        assert length > 0
        signed = dot(tuple(x-y for x,y in zip(p,q)),normal)
        assert signed**2 > threshold**2*length
    print('All four cap heights and six strict clearances verified.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
