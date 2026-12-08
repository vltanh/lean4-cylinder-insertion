"""An eight-axis zero-word family with one negative pair tending to octagonal clearance."""
from itertools import combinations
from typing import NamedTuple


class Q2(NamedTuple):
    a: int
    b: int = 0

    def __add__(x, y):
        return Q2(x.a + y.a, x.b + y.b)

    def __neg__(x):
        return Q2(-x.a, -x.b)

    def __sub__(x, y):
        return x + (-y)

    def __mul__(x, y):
        return Q2(x.a*y.a + 2*x.b*y.b, x.b*y.a + x.a*y.b)

    def sign(x):
        t = x.a if x.a*x.a > 2*x.b*x.b else x.b
        return (t > 0) - (t < 0)


def sub(p, q):
    return p[0]-q[0], p[1]-q[1]


def turn(p):
    return -p[1], p[0]


def dot(p, q):
    return p[0]*q[0] + p[1]*q[1]


def verify():
    z, two, r = Q2(0), Q2(2), Q2(0, 1)
    foot = [(two,z), (r,r), (z,two), (-r,r), (-two,z), (-r,-r), (z,-two), (r,-r)]
    speeds = [Q2(-20), Q2(40), Q2(1), Q2(89), Q2(1), Q2(1), Q2(-20,39), Q2(50,21)]
    velocity = [(z,z)]
    for i, s in enumerate(speeds):
        dx,dy = turn(sub(foot[(i+1)%8], foot[i]))
        x,y = velocity[-1]
        velocity.append((x+s*dx, y+s*dy))
    assert velocity[-1] == velocity[0]
    order = [2,3,4,5,6,7,1,0]
    for i,j,k in combinations(order, 3):
        assert dot(turn(sub(velocity[j],velocity[i])), sub(velocity[k],velocity[i])).sign() > 0
    for i,j in combinations(order, 2):
        dv = sub(velocity[j], velocity[i])
        n = turn(dv)
        signed = dot(sub(foot[i],foot[j]),n)
        assert signed.sign() == (-1 if {i,j} == {0,1} else 1)
        length = dot(n,n)
        assert length.sign() > 0
        gap = signed*signed - Q2(4)*(two-r)*length
        assert gap.sign() == (0 if (i-j)%8 in (1,7) else 1)
    print('Verified 56 positive determinants, one negative edge, and all 28 limiting clearances.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
