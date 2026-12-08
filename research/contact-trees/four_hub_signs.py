"""Exact rational regressions of the signed torque and the chart-sector counts."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product


def circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def verify_child(c,y,t,h,v,w):
    r=t-c
    n=(c,y,0)
    m=(-y,c,0)
    foot=(t*c-h*v*y,t*y+h*v*c,h*w)
    direction=(w*y,-w*c,v)
    length=(h*v+y)/w
    z=(h+v*y)/w
    q=(1,0,z)
    assert tuple(foot[i]+length*direction[i] for i in range(3))==tuple(q[i]+r*n[i] for i in range(3))
    torque=cross(q,tuple(-s for s in n))
    assert torque==(z*y,-z*c,-y)
    assert tuple(abs(w)*s for s in torque)==((1 if w>0 else -1)*y*(h+v*y),
                -(1 if w>0 else -1)*c*(h+v*y),-abs(w)*y)
    if y*v>=0 and y*w>=0:
        assert torque[0]>=0
    if c<=-r/2 and w<0:
        assert h+v*y>0 and torque[1]<0


count=0
angles=[Q(-3),Q(-1),Q(-2,3),Q(-1,5),Q(1,6),Q(2,3),Q(1),Q(3)]
for norm,offset,bearing in product(angles,(Q(0),Q(1,7),Q(2,3),Q(1),Q(2)),angles):
    c,y=circle(norm)
    t,h=circle(offset)
    v,w=circle(bearing)
    if 0<t-c<1:
        verify_child(c,y,t,h,v,w)
        count+=1


def impossible(pair):
    def favorable(octant):
        y,v,w=octant
        return y==v==w
    return all(y<0 for y,v,w in pair) or all(favorable(octant) for octant in pair)


octants=list(product((-1,1),repeat=3))
assert sum(map(impossible,combinations_with_replacement(octants,2)))==12
assert sum(map(impossible,product(octants,repeat=2)))==19
print(f'Checked {count} rational geometries and all 36 unordered bearing sectors (12 excluded).')
