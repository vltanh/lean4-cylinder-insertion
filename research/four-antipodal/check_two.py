"""Integer seven-label certificate for two nearly antipodal parallel pairs."""
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'rotation-kernel'))
import verify as v


def polynomials(data):
    P=[v.poly(0) for _ in range(3)];Q=P.copy();trace=0
    for l,ms,kind,arr in data['blocks']:
        assert kind in ('C','B','A') and ms and len(set(ms))==len(ms)
        assert all(0<=m<=l and m%2==ms[0]%2 for m in ms)
        assert l%2==0 or 0 not in ms
        H=sp.Matrix(arr)
        order=ms*2 if kind=='C' else ms
        assert H.shape==(len(order),len(order)) and H.is_symmetric()
        assert all(H[:j,:j].det()>0 for j in range(1,len(order)+1))
        for i,m in enumerate(order):
            cm=comb(2*l,l+m)
            if kind=='C': diag=(2 if i<len(ms) else 5)
            elif kind=='B':diag=2
            else:diag=20
            trace+=sp.Rational(diag*H[i,i]*(2 if m else 1),10**6*cm)
            for j,n in enumerate(order):
                if kind=='C':
                    if j<len(ms)<=i:continue
                    e=int(i>=len(ms))+int(j>=len(ms));sg=1
                else:e=0 if kind=='B' else 2;sg=-1
                c=sp.Rational(sg*H[i,j],10**6*cm)
                P[e]+=v.poly(c*sp.chebyshevt(m,v.X)*sp.chebyshevt(n,v.Y)*v.rotated(l,m,n,l%2))
                if m*n:Q[e]-=v.poly(c*sp.chebyshevu(m-1,v.X)*sp.chebyshevu(n-1,v.Y)*v.rotated(l,m,n,1-l%2))
    return trace,P,Q


if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('two_doublets.json').read_text())
    trace,P,Q=polynomials(data)
    caps=[sp.Rational(a,10**6) for a in data['caps']]
    assert len(caps)==3
    total=trace+2*caps[0]+20*caps[1]+20*caps[2]
    print('Upper bound on kernel sum',total,flush=True)
    assert total<0
    for e,(p,q,cap) in enumerate(zip(P,Q,caps)):
        for part in (p,q):
            assert part==v.poly(part.as_expr().xreplace({v.X:-v.X,v.Y:-v.Y}))
        h=v.poly(cap)-p
        j=h**2-v.poly((1-v.X**2)*(1-v.Y**2))*q**2
        for test in (h,j):
            if e<2:
                v.check(test,F(1),min_absolute_sum=F(3,4))
            else:
                v.check(test,F(1),max_absolute_sum=F(3,4))
