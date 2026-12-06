"""Exact Fourier and Bernstein certificate for the separation of direction axes."""
import json
from functools import cache
from fractions import Fraction as F
from math import comb
from pathlib import Path
import numpy as np
import sympy as sp

if not __debug__:
    raise RuntimeError('Run the certificate checker with Python assertions enabled')

X,Y,Z=sp.symbols('x y z')
def poly(expr): return sp.Poly(expr,X,Y,Z)
@cache
def core(l,m,n):
    # polynomial coefficient, after extracting sqrt(C_n/C_m)
    i,j=l+m,l+n
    answer=0
    for h in range(max(0,i-j),min(i,2*l-j)+1):
        exponent=j-i+2*h
        assert exponent%2==0
        answer+=((-1)**h*comb(2*l-j,h)*comb(j,i-h)
                 *((1+Z)/2)**(l-exponent//2)*((1-Z)/2)**(exponent//2))
    return sp.expand(answer)

def signs(m,sine):
    if m==0: return [] if sine else [(0,1)]
    return [(-m,1),(m,(-1)**(m+int(sine)))]

@cache
def rotated(l,m,n,sine):
    return sum(i*j*core(l,h,k) for h,i in signs(m,sine) for k,j in signs(n,sine))

def generate(filename, number):
    P,Q=poly(0),poly(0)
    total=0
    for l,ms,H in json.loads(Path(__file__).with_name(filename).read_text()):
        H=sp.Matrix(H)
        assert H.shape == (len(ms), len(ms)) and ms and len(set(ms)) == len(ms)
        assert l % 2 == 0 or 0 not in ms
        assert H.is_symmetric() and all(H[:k,:k].det()>0 for k in range(1,len(ms)+1))
        assert all(0<=m<=l and m%2==ms[0]%2 for m in ms)
        for i,m in enumerate(ms):
            C=comb(2*l,l+m)
            total+=sp.Rational(H[i,i]*(2 if m else 1),10**6*C)
            for j,n in enumerate(ms):
                coef=sp.Rational(H[i,j],10**6*C)
                if not coef:continue
                P+=poly(coef*sp.chebyshevt(m,X)*sp.chebyshevt(n,Y)*rotated(l,m,n,l%2))
                if m*n:
                    Q-=poly(coef*sp.chebyshevu(m-1,X)*sp.chebyshevu(n-1,Y)*rotated(l,m,n,1-l%2))
    assert P.as_expr().subs({X: 1, Y: 1, Z: 1}) == total
    for part in (P, Q):
        assert part == poly(part.as_expr().xreplace({X: Y, Y: X}))
    H=-(number-1)*P-poly(total)
    J=H**2-(number-1)**2*poly((1-X**2)*(1-Y**2))*Q**2
    print("Trace",total,flush=True)
    return H,J

PREC=2**27
def bernstein(p, zbound):
    # Lower bounds on the Bernstein coefficients in the root box [-b,b]^3.
    deg=tuple(map(int,p.degree_list()))
    arr=np.zeros(tuple(d+1 for d in deg),dtype=object)
    for exps,c in p.terms():arr[exps]=F(c)
    for axis,(n,b) in enumerate(zip(deg,(F(1), F(1), zbound))):
        M=np.array([[sum(F(comb(i,k)*comb(j,k),comb(n,k))*(-b)**(j-k)*(2*b)**k
                         for k in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)],dtype=object)
        arr=np.moveaxis(np.tensordot(M,arr,axes=(1,axis)),0,axis)
    assert max(abs(t)*PREC for t in arr.flat)<2**60
    return np.array([int((t*PREC)//1) for t in arr.flat],dtype=np.int64).reshape(arr.shape)

def split(arr,axis):
    cur=arr.swapaxes(0,axis);left=[cur[0]];right=[cur[-1]]
    while len(cur)>1:
        cur=(cur[:-1]+cur[1:])//2
        left.append(cur[0]);right.append(cur[-1])
    return np.stack(left).swapaxes(0,axis),np.stack(right[::-1]).swapaxes(0,axis)

def check(p, zbound, min_absolute_sum=F(0), *, clearance=F(153,200), max_absolute_sum=None):
    B=bernstein(p, zbound); stack=[(0,-2**30,2**30,-2**30,2**30,B)];count=0;deep=0
    # Integral dyadics parameterize x,y; z is never needed for domain rejection.
    while stack:
        level,x0,x1,y0,y1,b=stack.pop();count+=1;deep=max(deep,level)
        if (y1-x0)*clearance.denominator < clearance.numerator*2**30 or b.min()>0:continue
        if min_absolute_sum and max(x1+y1,-x0-y0)*min_absolute_sum.denominator < min_absolute_sum.numerator*2**30:
            continue
        if max_absolute_sum is not None and max(x0+y0,-x1-y1)*max_absolute_sum.denominator > max_absolute_sum.numerator*2**30:
            continue
        if level>=75: raise ValueError(("not certified",level,x0,x1,y0,y1,b.min()))
        ax=level%3
        l,r=split(b,ax)
        mx=(x0+x1)//2;my=(y0+y1)//2
        stack.append((level+1,x0,mx if ax==0 else x1,y0,my if ax==1 else y1,l))
        stack.append((level+1,mx if ax==0 else x0,x1,my if ax==1 else y0,y1,r))
    print("Boxes",count,"maximum depth",deep,flush=True)

if __name__=='__main__':
    cases = [
        ('nine.json', 9, F(70711,100000), F(153,200)),
        ('ten.json', 10, F(1), F(153,200)),
        ('nine-upper.json', 9, F(1), F(79,100)),
    ]
    for name, n, bound, clearance in cases:
        print(name, flush=True)
        for p in generate(name, n):
            check(p, bound, clearance=clearance)
