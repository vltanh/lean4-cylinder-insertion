from fractions import Fraction as F
from math import factorial
from functools import cache
@cache
def sin_bounds(theta):
    if theta<0:
        a,b=sin_bounds(-theta)
        return -b,-a
    if theta==90:return F(1),F(1)
    def series(a,k):return sum((-1)**i*a**(2*i+1)/factorial(2*i+1) for i in range(k+1))
    return series(theta*F(314159,18000000),5),series(theta*F(314160,18000000),6)
@cache
def points():
    out=[]
    for y in (-90,-75,-60,-45,-30,-15,0,6,10,12,13):
        target=sin_bounds(y)[1]+F(383,500)
        lo,hi=-1400,9000
        while lo<hi:
            mid=(lo+hi)//2
            if sin_bounds(F(mid,100))[0]>=target:hi=mid
            else:lo=mid+1
        assert sin_bounds(F(lo,100))[0]>=target
        out.append((y,lo))
    return out
def upper(x,y):
    result=[]
    def sm(v):return str(v)if v>=0 else f'(- {-v})'
    # On each displayed interval, arcsin(sin(y)+0.766) is convex.
    for (l,a),(h,b) in zip(points(),points()[1:]):
        dy,dx=h-l,b-a
        result.append(f'(or (< {y} {sm(l)})(> {y} {sm(h)})(<= (- (* {100*dy} {x}) (* {dx} {y})) {sm(a*dy-l*dx)}))')
    return result
