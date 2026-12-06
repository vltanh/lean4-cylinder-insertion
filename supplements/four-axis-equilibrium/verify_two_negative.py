"""Exact Bernstein positivity certificate and order-label audit for two negative multipliers."""
from fractions import Fraction
from itertools import product, permutations
from math import comb
import sympy as sp
from orders import E, VERTEX_ACTIONS

s,t=sp.symbols('s t')
r=sp.Rational(87,100)
den=2-s-(1-s)*t
poly=sp.Poly((1-r)*den-(2+s-r)*t*(r*den-1),s,t)
D=poly.degree(s),poly.degree(t)

def bernstein_on(i,j,N):
    # Power coefficients under s=(i+u)/N, t=(j+v)/N in [0,1]^2.
    a={}
    for (m,n),c in poly.terms():
        c=Fraction(c)/N**(m+n)
        for k in range(m+1):
            for l in range(n+1):
                k0=(k,l)
                a[k0]=a.get(k0,0)+c*comb(m,k)*i**(m-k)*comb(n,l)*j**(n-l)
    b=[]
    for h in range(D[0]+1):
        for z in range(D[1]+1):
            b.append(sum(v*Fraction(comb(h,k),comb(D[0],k))*Fraction(comb(z,l),comb(D[1],l))
                         for (k,l),v in a.items() if k<=h and l<=z))
    return min(b)

for N in [1,2,4,8,16]:
    minima=[bernstein_on(i,j,N) for i,j in product(range(N),repeat=2)]
    if min(minima)>0:
        print(f'Proved positivity on {N} x {N} cells; least Bernstein coefficient = {min(minima)}')
        break
else:
    raise AssertionError('Bernstein certificate failed')

order=(0,1,4,2,3,5)
for rankorder in [order,order[::-1]]:
    # A~02 and B~13 are the lower intermediate edges and C~03,D~12 the
    # upper intermediates. C and D may occur in either order.
    assert any(tuple(action[e] for e in rankorder)[:3]==(0,1,4)
               and set(tuple(action[e] for e in rankorder)[3:5])=={2,3}
               and tuple(action[e] for e in rankorder)[5]==5 for action in VERTEX_ACTIONS)
