"""Check three almost antipodal doublets using kernels on two types of frames."""
import json
from fractions import Fraction
from math import comb
from pathlib import Path
import sympy as sp
from verify import X,Y,Z,poly,rotated,check


def polynomials():
    data=json.loads(Path(__file__).with_name('wide.json').read_text())
    caps=[sp.Rational(v,10**6) for v in data['caps']]
    p=[poly(0) for _ in caps]
    q=[poly(0) for _ in caps]
    trace=0
    for l,ms,kind,entries in data['blocks']:
        matrix=sp.Matrix(entries)
        assert kind in ('C','A','B')
        assert ms and len(set(ms)) == len(ms) and (l % 2 == 0 or 0 not in ms)
        order=ms*2 if kind=='C' else ms
        assert matrix.shape==(len(order),len(order))
        assert matrix.is_symmetric() and all(matrix[:k,:k].det()>0 for k in range(1,len(order)+1))
        assert all(0<=m<=l and m%2==ms[0]%2 for m in ms)
        for i,m in enumerate(order):
            C=comb(2*l,l+m)
            trace+=sp.Rational(matrix[i,i]*(2 if m else 1)*(1 if kind=='C' else 2),10**6*C)
            for j,n in enumerate(order):
                if kind=='C':
                    if j<len(ms)<=i:continue
                    t=int(i>=len(ms))+int(j>=len(ms))
                    sign=1
                else:
                    t=0 if kind=='B' else 2
                    sign=-1
                a=sp.Rational(sign*matrix[i,j],3*10**6*C)
                p[t]+=poly(a*sp.chebyshevt(m,X)*sp.chebyshevt(n,Y)*rotated(l,m,n,l%2))
                if m*n:
                    q[t]-=poly(a*sp.chebyshevu(m-1,X)*sp.chebyshevu(n-1,Y)*rotated(l,m,n,1-l%2))
    total=trace+6*caps[0]+18*caps[1]+6*caps[2]
    print('Upper bound on kernel sum',total,flush=True)
    assert total<0
    for t,(P,Q,cap) in enumerate(zip(p,q,caps)):
        for part in (P,Q):
            assert part==poly(part.as_expr().xreplace({X:-X,Y:-Y}))
        H=poly(cap)-P
        J=H**2-poly((1-X**2)*(1-Y**2))*Q**2
        yield H,J,Fraction(0 if t==2 else 151,200)


if __name__=='__main__':
    for H,J,min_sum in polynomials():
        check(H,Fraction(1),min_sum)
        check(J,Fraction(1),min_sum)
