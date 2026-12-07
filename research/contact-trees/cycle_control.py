"""Certify a nine-vertex contact cycle at clearance 3/4 using a one-parameter bracket."""
from fractions import Fraction as Q
from itertools import combinations
from path_control import I, R, apply, circle, cross, dot, root

PARAMETERS = (
    (-1574606502, 242137661), (-818902927, 1257437466),
    (-1464465583, 34103521), (-922591176, 456209685),
    (-3576647743, 763881562), (-1479704661, 22505929),
    (-972851605, 439919234), (926306365, 843858886),
)
RADIUS = 1000
LOWER = Q(7686,10000)


def interval_slacks(left, right):
    frame = ((1,0,0),(0,1,0),(0,0,1))
    poses = [frame]
    for k, (nu, vu) in enumerate(PARAMETERS):
        c,s = circle(nu)
        if k == 7:
            ca,sa = circle(vu+left)
            cb,sb = circle(vu+right)
            assert 0 <= vu+left <= vu+right <= 10**9
            # On 0 <= h <= 1, (1-h²)/(1+h²) decreases and 2h/(1+h²) increases.
            a,b = I(cb,ca),I(sa,sb)
            assert b.lo > 0
        else:
            a,b = circle(vu)
            assert a*a + b*b == 1 and b
        t = c+R
        h = root(1 - t*t)
        p = (t*c-h*a*s,t*s+h*a*c,h*b)
        u = (b*s,-b*c,a)
        frame = tuple(apply(frame,col) for col in (p,cross(u,p),u))
        poses.append(frame)
    count = 0
    for i,j in combinations(range(len(poses)),2):
        if j == i+1:
            continue
        p,_,u = poses[i]
        q,_,v = poses[j]
        n = cross(u,v)
        norm = dot(n,n)
        assert norm.lo > 0
        gap = dot(tuple(x-y for x,y in zip(p,q)),n)
        if (i,j) == (0,8):
            closing_slack = gap*gap - R**2*norm
        else:
            assert (gap*gap - LOWER**2*norm).lo > 0
            count += 1
    assert count == 27
    return closing_slack


def check():
    # Every parameter in the closed bracket has eight exact path contacts via
    # the construction. All 27 non-cycle pairs pass throughout the bracket.
    enclosure = interval_slacks(-RADIUS,RADIUS)
    assert enclosure.lo <= 0 <= enclosure.hi
    a = interval_slacks(-RADIUS,-RADIUS)
    b = interval_slacks(RADIUS,RADIUS)
    assert (a.hi < 0 < b.lo) or (b.hi < 0 < a.lo)
    # Continuity supplies a root. Positive cross norm at that root makes its
    # endpoints a ninth exact contact. The full contact graph is a 9-cycle.
    print('Verified nine cycle contacts at 3/4 and all 27 other distances strictly above 0.7686.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    check()
