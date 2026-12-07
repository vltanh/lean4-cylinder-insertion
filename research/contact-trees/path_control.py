"""Certify a nine-axis path at clearance 3/4 with all 28 other distances above .7688."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt


PARAMETERS = (
    (-1531950538, 237097055), (-818793032, 1243779402),
    (-1462562782, 34247763), (-915530010, 444710806),
    (-3523905327, 753241261), (-1478974393, 28547307),
    (-966781624, 442153617), (918782138, 840831539),
)
R = Q(3,4)
LOWER = Q(7688,10000)


class I:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = lo, lo if hi is None else hi

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __add__(self, other):
        v = other if isinstance(other,I) else I(other)
        return I(self.lo+v.lo, self.hi+v.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        v = other if isinstance(other,I) else I(other)
        ends = [x*y for x in (self.lo,self.hi) for y in (v.lo,v.hi)]
        return I(min(ends), max(ends))

    __rmul__ = __mul__


def root(q):
    assert q > 0
    den = 1 << 100
    low = isqrt((q.numerator*den**2)//q.denominator)
    lo, hi = Q(low,den), Q(low+1,den)
    assert lo**2 <= q <= hi**2
    return I(lo,hi)


def circle(k):
    h = Q(k,10**9)
    return (1-h*h)/(1+h*h), 2*h/(1+h*h)


def cross(a,b):
    x,y,z = a
    u,v,w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def apply(columns, vector):
    return tuple(dot(row,vector) for row in zip(*columns))


def check():
    # Frame columns are (p, u cross p, u). For each edge, (c,s,0) is
    # the oriented common normal in the parent's frame, t=c+R and h²=1−t².
    frame = ((1,0,0),(0,1,0),(0,0,1))
    poses = [frame]
    for nu, vu in PARAMETERS:
        c,s = circle(nu)
        a,b = circle(vu)
        assert c*c+s*s == 1 and a*a+b*b == 1 and b
        t = c+R
        h = root(1-t*t)
        p = (t*c-h*a*s, t*s+h*a*c, h*b)
        u = (b*s,-b*c,a)
        # u is a unit normal-plane direction; p=t*n+h*(u cross n).
        # Thus each step is tangent, n·(p−(1,0,0))=R and b!=0 makes the
        # parent–child distance exactly R. Rotations preserve these facts.
        frame = tuple(apply(frame,column) for column in (p,cross(u,p),u))
        poses.append(frame)
    count = 0
    for i,j in combinations(range(len(poses)),2):
        if j==i+1:
            continue
        p,_,u = poses[i]
        q,_,v = poses[j]
        n = cross(u,v)
        norm = dot(n,n)
        assert norm.lo > 0
        gap = dot(tuple(x-y for x,y in zip(p,q)),n)
        assert (gap*gap-LOWER**2*norm).lo > 0
        count += 1
    assert count == 28
    print('Verified 8 path contacts at 3/4 and 28 other distances strictly above 0.7688.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    check()
