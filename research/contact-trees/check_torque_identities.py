"""Independent exact check of the common-normal, torque and midpoint identities."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def scale(x,a):
    return tuple(x*v for v in a)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sub(a,b):
    return add(a,scale(-1,b))


def sqrtq(a):
    s=Q(isqrt(a.numerator),isqrt(a.denominator))
    assert s*s==a
    return s


def check(t,az,foot):
    p=(1,0,0);u=(0,0,1)
    k,rho=circle(t)
    ex,ey=circle(az)
    n=(-ey,ex,0)
    v=(rho*ex,rho*ey,k)
    a,b=circle(foot)
    q=add(scale(a,n),scale(b,cross(v,n)))
    H=dot(p,v);J=dot(q,u);s=1-k*k
    assert s==rho*rho and dot(q,q)==1 and dot(q,v)==0
    ta=(J+k*H)/s;tb=(H+k*J)/s
    qa=add(p,scale(ta,u));qb=add(q,scale(tb,v))
    delta=sub(qb,qa)
    assert dot(delta,u)==dot(delta,v)==0
    R=abs(dot(delta,n))
    if not R:
        return False
    dx,dy=q[0]-1,q[1]
    d=dx*dx+dy*dy
    h=sqrtq(d-R*R)
    sols={((i*h*dx+j*R*dy)/d,(i*h*dy-j*R*dx)/d) for i,j in product((-1,1),repeat=2)}
    assert (ex,ey) in sols
    direct=sub(scale(H+k*J,u),scale(J+k*H,v))
    original=cross(qa,cross(u,v))
    assert direct==scale(s,original)
    coefficient=ex*q[0]+ey*q[1]-k*k*ex
    stable=(coefficient*ex,coefficient*ey,k*H)
    assert stable==scale(k,original)
    twice_mid=add(qa,qb)
    scaled_mid=add(scale(s,add(p,q)),add(scale(J+k*H,u),scale(H+k*J,v)))
    assert scale(s,twice_mid)==scaled_mid
    return True

tests=0
for t,az,foot in product((Q(1,10**12),Q(1,10000),Q(1,3),Q(3,2),Q(10000)),
                          (Q(-777,31),Q(-3,7),Q(0),Q(4,5),Q(11,3)),
                          (Q(-9,17),Q(0),Q(1,3),Q(5,2))):
    tests+=check(t,az,foot)
print('Verified',tests,'nonzero rational examples, including near-parallel axes at half angle 1e-12.')
