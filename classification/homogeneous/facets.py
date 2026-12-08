"""Exact rational outer polygon for (bearing, bearing) in degrees at clearance 153/200."""
from math import factorial,gcd
from fractions import Fraction as Q
from bisect import bisect_right
from functools import lru_cache

@lru_cache(maxsize=1)
def facets():
    # 3.14159 < pi by Machin's equality and its alternating arctangent series.
    def at(q,n):
        a=sum((-1)**k*q**(2*k+1)/(2*k+1) for k in range(n+1))
        b=a-(-1)**n*q**(2*n+1)/(2*n+1)
        return min(a,b),max(a,b)
    a,b=at(Q(1,5),11);c,e=at(Q(1,239),4);low=Q(314159,100000)
    assert 16*a-4*e>low
    S=32;d=Q(153,200);scale=10**9
    upper=[]
    for j in range(104*S+1):
        x=j*low/(180*S);co=sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(9))
        q=co*scale
        upper.append(-(-q.numerator//q.denominator))
    assert upper==sorted(upper,reverse=True) and upper[-1]+scale<d*scale
    neg=[-a for a in upper]
    boundary=[(i+1,bisect_right(neg,u-d*scale)) for i,u in enumerate(upper[:-1])]
    # No b cell at a=j/S where the upper bound is too small with b=0.
    boundary=[p for p in boundary if p[1]>0]
    weights=[(a,b) for a in range(1,9) for b in range(1,a+1) if gcd(a,b)==1]
    return [(S*a,S*b,max(a*i+b*j for i,j in boundary)) for a,b in weights]

if __name__=='__main__':print(facets())
