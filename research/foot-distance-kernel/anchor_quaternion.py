"""Exact two-point Fourier polynomials in the closest-axis quaternion chart."""
from fractions import Fraction as F
from functools import cache
from math import comb,lcm
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rotation-kernel'))
import verify as V


def gaussian(n):
    return ((1,0),(0,1),(-1,0),(0,-1))[n%4]


@cache
def coefficients(l,m,n,sine):
    # Each integer monomial coefficient below precedes the 1/C_m normalization.
    co={}
    for h,si in V.signs(m,sine):
      for k,sj in V.signs(n,sine):
        H,K=l+h,l+k
        for j in range(max(0,H-K),min(H,2*l-K)+1):
            # t^H from (1+ie+(-c-ib)t)^(2l-K) ((c-ib)+(1-ie)t)^K
            a=2*l-K-j; d=H-j; cc=K-d
            sc=si*sj*(-1)**j*comb(2*l-K,j)*comb(K,d)
            def conv(r,t):
                return [sum(comb(r,i)*comb(t,n-i)*(-1)**(n-i)
                         for i in range(max(0,n-t),min(n,r)+1))for n in range(r+t+1)]
            cb=conv(j,cc);ce=conv(a,d)
            for v,x in enumerate(cb):
                for e,y in enumerate(ce):
                    v0=x*y*sc*gaussian(v+e)[0]
                    if v0:
                        key=(v,j+cc-v,e)
                        co[key]=co.get(key,0)+v0
    return {k:x for k,x in co.items() if x}


def mulnorm(q):
    out=dict(q)
    for exp,a in q.items():
        for i in range(3):
            t=list(exp);t[i]+=2;k=tuple(t);out[k]=out.get(k,0)+a
    return out


def polynomials(blocks):
    L=max(t[0]for t in blocks);mult=10**6*lcm(*(comb(2*l,l+m) for l,ms,H in blocks for m in ms))
    layers=[{} for i in range(L+1)]
    for l,ms,H in blocks:
        for i,m in enumerate(ms):
            for j,n in enumerate(ms):
                a=H[i][j]*(mult//(10**6*comb(2*l,l+m)))
                if a:
                    for k,c in coefficients(l,m,n,l%2).items():
                        layers[l][k]=layers[l].get(k,0)+a*c
    q={};den={(0,0,0):mult}
    for l in range(1,L+1):
        q=mulnorm(q);den=mulnorm(den)
        for k,a in layers[l].items():q[k]=q.get(k,0)+a
    return q,den,L


def interval_bern(q,low,high):
    d=tuple(max(k[i] for k in q)for i in range(3))
    A=np.full(tuple(1+x for x in d),0,dtype=object)
    for k,c in q.items():A[k]=F(c)
    for axis,n in enumerate(d):
        lo,hi=low[axis],high[axis]
        M=np.array([[sum(F(comb(i,k)*comb(j,k),comb(n,k))*lo**(j-k)*(hi-lo)**k
                        for k in range(min(i,j)+1)) for j in range(n+1)]for i in range(n+1)],dtype=object)
        A=np.moveaxis(np.tensordot(M,A,axes=(1,axis)),0,axis)
    return A


def checkroot(data, upper):
    from anchor_cells import cells,possible
    from check_foot_kernel import lower as round_lower
    from itertools import product
    cube=tuple(data['cube'])
    if cube not in cells(3):
        raise ValueError('Expected an original closest-foot cube')
    bound=F(data['anchor_bound'])
    blocks=data['blocks'];q,den,L=polynomials(blocks)
    scale=den[0,0,0]
    lower=tuple(F(x,8) for x in cube);higher=tuple(F(x+1,8) for x in cube)
    diff={a:(bound*den.get(a,0)-q.get(a,0))/scale for a in q.keys()|den.keys()}
    B=round_lower(interval_bern(diff,lower,higher))
    stack=[(cube,3,B)];num=0
    while stack:
        cell,depth,A=stack.pop();num+=1
        n=2**depth
        if not possible(cell,n):continue
        b,c,e=cell;S=b*b+e*e;C=(c+1)**2+n*n
        foot_ok=(C-S)*upper.denominator<=upper.numerator*(C+S)
        if foot_ok and A.min()>0:continue
        if depth>=20:raise ValueError(('anchor limit',cell,depth,foot_ok,A.min(),float(bound),num))
        if A.min()>0:
            for bits in product(range(2),repeat=3):
                stack.append((tuple(2*x+y for x,y in zip(cell,bits)),depth+1,A))
        else:
            for i,aa in enumerate(V.split(A,0)):
                for j,bb in enumerate(V.split(aa,1)):
                    for k,cc in enumerate(V.split(bb,2)):
                        stack.append(((2*b+i,2*c+j,2*e+k),depth+1,cc))
    return num
