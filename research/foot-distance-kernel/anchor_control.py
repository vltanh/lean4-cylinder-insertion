"""Check closest-pair normalization on the exact lower-clearance control."""
from fractions import Fraction as F
from itertools import combinations
from math import lcm,prod
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str((ROOT/'foot-distance-kernel').resolve()))
sys.path.insert(0,str((ROOT/'packing-witness').resolve()))
from verify import frame,dot
from anchor_cells import cells

def conj(q): return q[:1]+[-x for x in q[1:]]
def mul(q,r):
 a,b,c,d=q;e,f,g,h=r
 return [a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e]
def reverse(q):return mul(q,[0,0,1,0])
def closeframes(raw):
 ps=[frame(q)[0] for q in raw]
 a,b=max(combinations(range(9),2),key=lambda pair:dot(ps[pair[0]],ps[pair[1]]))
 q=list(raw);U,V=map(lambda i:frame(q[i])[1],(a,b))
 if dot(U,V)<0:q[b]=reverse(q[b])
 def config(a,b):
    R=[mul(conj(q[a]),q[i]) for i in [a,b,*[j for j in range(9) if j not in (a,b)]]]
    R=[[x if z[0]>=0 else -x for x in z] for z in R]
    return R
 R=config(a,b)
 if prod(-1 if x<0 else 1 for x in R[1][1:])<0:R=config(b,a)
 ss=[1]+[-1 if x<0 else 1 for x in R[1][1:]]
 assert prod(ss)==1
 R=[[x*s for x,s in zip(z,ss)] for z in R]
 for i in range(2,9):
    w,x,y,z=R[i]
    if w*w+x*x<y*y+z*z:R[i]=reverse(R[i])
    if R[i][0]<0:R[i]=[-v for v in R[i]]
 R[2:]=sorted(R[2:],key=lambda q:frame(q)[0][1],reverse=True)
 return R

def check():
 data=json.loads((ROOT/'packing-witness/nine-refined.json').read_text());R=closeframes(data['quaternions'])
 target=F(*data['clearance']);foot=frame(R[1])[0][1]
 B=[F(x,R[1][0]) for x in R[1][1:]]
 b,c,e=B
 t=c/b if b else F(0)
 assert c==b*t and min(b,t,e)>=0
 assert target**2*(1+t*t)*(1+e*e)<=4*e*e
 assert 77*e*e<23 and b*b*(77-23*t*t)<23-77*e*e
 cell=tuple(int(8*x) for x in B)
 print('closest foot dot',round(float(foot),7),'second quaternion',list(map(float,B)),cell, (cells(3).index(cell) if cell in cells(3) else None),flush=True)
 assert R[0][1:]==[0]*3 and all(x>=0 for x in B) and foot>F(1,2) and frame(R[1])[1][2]>F(3,4)
 for i,j in combinations(range(9),2):
    pi,ui=frame(R[i]);pj,uj=frame(R[j])
    c,z=dot(pi,pj),abs(dot(ui,uj))
    assert c<=foot
    assert (1-c)**2>=target**2*(1-z*z)
    if (4+target**2)*z>=4-target**2:
        assert 4*c+target**2<=(4-target**2)*z
    from verify import cross
    n=cross(ui,uj);diff=tuple(x-y for x,y in zip(pi,pj));v=dot(diff,n)
    assert dot(diff,diff)>=target**2 and v*v>=target**2*dot(n,n)
 for q in R[2:]:
    w,x,y,z=q;assert w>=0 and w*w+x*x>=y*y+z*z
 assert all(frame(R[i])[0][1]>=frame(R[i+1])[0][1] for i in range(2,8))
 for q in R[2:]:
    original_foot,original_direction=frame(q)
    if abs(q[1])>abs(q[3]):q=reverse(q)
    assert q[3]
    chart=[F(a,q[3]) for a in q]
    N=sum(a*a for a in chart)
    assert chart[3]==1 and abs(chart[1])<=1
    assert target**2*N<=8 and (1-foot)*N<=4
    scale=lcm(*(a.denominator for a in chart))
    p,u=frame([int(a*scale) for a in chart])
    assert p==original_foot and abs(dot(u,original_direction))==1
 print('All seven outsider axes verified in the bounded three-coordinate chart.')
if __name__=='__main__':check()
