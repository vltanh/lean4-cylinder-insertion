"""Generate outward integer sine bounds and the angular error bounds for the belt test."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
import sys

GRID = 16
SCALE = 10**8

def atan_bounds(inverse):
    def partial(n):
        return sum((-1)**k * Q(1, (2*k + 1)*inverse**(2*k+1)) for k in range(n))
    return partial(10), partial(11)

a,b = atan_bounds(5)
c,d = atan_bounds(239)
pi_lo, pi_hi = 16*a - 4*d, 16*b - 4*c

@lru_cache(None)
def sine(angle):
    """Bounds for sine of angle/GRID degrees, in units 1/SCALE."""
    if not 0 <= angle <= 90*GRID:
        raise ValueError("Angle outside acute chart")
    if angle == 90*GRID:
        return SCALE, SCALE
    def partial(pi, n):
        x=pi*angle/(180*GRID)
        return sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(n))
    l=partial(pi_lo, 8)*SCALE
    h=partial(pi_hi, 9)*SCALE
    return l//1, -(-h//1)

def cosine(angle):
    return sine(90*GRID-angle)

def error(limit, gap):
    """Round atan(sin(limit) cot(gap/2)) upward onto the angular grid."""
    if gap == 0:
        return 90*GRID
    if gap == 180:
        return 0
    gap = GRID*gap//2
    hi,lo=90*GRID,0
    while hi-lo>1:
        b=(hi+lo)//2
        if sine(b)[0]*sine(gap)[0]*SCALE >= sine(limit*GRID)[1]*cosine(b)[1]*cosine(gap)[1]:
            hi=b
        else:
            lo=b
    return hi

if __name__=='__main__':
    limit=int(sys.argv[1])
    print(GRID,SCALE,limit)
    print(*(sine(i)[1] for i in range(90*GRID+1)))
    print(*(error(limit,d) for d in range(181)))
