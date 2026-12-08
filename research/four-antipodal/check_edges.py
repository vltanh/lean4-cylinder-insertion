"""Exact upper and lower bounds on the number of compatible skew pairs."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import sys
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rotation-kernel'))
import verify as v


def polys(data):
    p,q=v.poly(0),v.poly(0);trace=0
    for l,ms,arr in data['blocks']:
        H=sp.Matrix(arr)
        assert ms and len(set(ms))==len(ms) and all(0<=m<=l and m%2==ms[0]%2 for m in ms) and not(l%2 and 0 in ms)
        assert H.shape==(len(ms),len(ms)) and H.is_symmetric() and all(H[:k,:k].det()>0 for k in range(1,len(ms)+1))
        for i,m in enumerate(ms):
            cm=comb(2*l,l+m)
            trace+=sp.Rational(H[i,i]*(2 if m else 1),10**6*cm)
            for j,n in enumerate(ms):
                c=sp.Rational(H[i,j],10**6*cm)
                p+=v.poly(c*sp.chebyshevt(m,v.X)*sp.chebyshevt(n,v.Y)*v.rotated(l,m,n,l%2))
                if m*n:q-=v.poly(c*sp.chebyshevu(m-1,v.X)*sp.chebyshevu(n-1,v.Y)*v.rotated(l,m,n,1-l%2))
    return trace,p,q
if __name__=='__main__':
    for name,m in [('edge_minimum',1),('edge_maximum',27)]:
        data=json.loads(Path(__file__).with_name(name+'.json').read_text())
        trace,p,q=polys(data)
        caps=[sp.Rational(a,10**6) for a in data['caps']]
        assert len(caps)==2
        assert caps[0]>=caps[1] if m==1 else caps[0]<=caps[1]
        total=9*trace+2*m*caps[0]+(72-2*m)*caps[1]
        print(name,'upper sum',total,flush=True)
        assert total<0
        for k in (p,q):
            assert k==v.poly(k.as_expr().xreplace({v.X:-v.X,v.Y:-v.Y}))
        for e,cap in enumerate(caps):
            h=v.poly(cap)-p
            j=h**2-v.poly((1-v.X**2)*(1-v.Y**2))*q**2
            for r in (h,j):
                if e==0:
                    v.check(r,F(1),min_absolute_sum=F(3,4))
                else:
                    v.check(r,F(1),max_absolute_sum=F(3,4))
