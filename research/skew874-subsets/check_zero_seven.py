"""Exact proper-subset controls for the zero determinant word in class 874."""
from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

def cs(pair):
    a,b=pair
    return F(a*a-b*b,a*a+b*b), F(2*a*b,a*a+b*b)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

def pose(angles):
    co,si=cs(angles[0]); az=(co,si,0); lateral=(-si,co,0)
    co,si=cs(angles[1]); u=(az[0]*si,az[1]*si,co)
    co,si=cs(angles[2]); p=tuple(co*x+si*y for x,y in zip(lateral,cross(u,lateral)))
    assert dot(p,p)==dot(u,u)==1 and dot(p,u)==0
    return p,u

def verify():
    data=json.loads(Path(__file__).with_name('zero-seven.json').read_text())
    assert set(data)=={'1','2','3'}
    for k in (1,2,3):
        axes=list(map(pose,data[str(k)]))
        assert len(axes)==7
        distances=[]
        for i,j in combinations(range(7),2):
            p,u=axes[i];q,v=axes[j]
            n=cross(u,v); den=dot(n,n); assert den>0
            B=dot(tuple(x-y for x,y in zip(p,q)),n)
            assert (B<0)==(i>=7-k)
            distances.append(B*B/den)
        for i,j,h in combinations(range(7),3):
            assert dot(axes[i][1],cross(axes[j][1],axes[h][1]))>0
        shortest=min(distances)
        scale=10**6
        lower=isqrt(shortest.numerator*scale**2//shortest.denominator)
        assert lower>=800000
        assert shortest > F(lower,scale)**2
        print(k, 'marked vertices, all 21 distances clear', lower, '/ 1000000')
    # Every seven indices of the nine-label pattern have one of these induced shapes.
    gids=range(9); labels={6,7,8}
    assert sum(1<<(j*(j-1)//2+i) for i,j in combinations(sorted(labels),2))==51673825280
    matched={k:0 for k in (1,2,3)}
    for I in combinations(gids,7):
        k=sum(i in labels for i in I)
        assert tuple(i for i,j in enumerate(I) if j in labels)==tuple(range(7-k,7))
        matched[k]+=1
    assert matched=={1:3,2:18,3:15}
    print('Covered all 36 seven-index restrictions of the zero word.')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run with assertions enabled.')
    verify()
