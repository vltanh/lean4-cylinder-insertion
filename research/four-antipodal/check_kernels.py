from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
from math import comb
import sympy as sp
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'rotation-kernel'))
from verify import X,Y,Z,poly,rotated,bernstein,split

def verify(M,r,cap_increment=0):
 data=json.loads(Path(__file__).with_name(f'tournament{M}.json').read_text())
 edges=list(combinations(range(4),2))
 if len(data['caps']) != len(edges) or any(type(cap) is not int for cap in data['caps']):
  raise ValueError(f'Expected one integer cap for every edge of tournament {M}')
 caps=[sp.Rational(i+cap_increment,10**6) for i in data['caps']]
 P=[poly(0) for _ in edges];Q=P.copy();trace=0
 for l,ms,entries in data['blocks']:
  if (type(l) is not int or l < 0 or not ms or len(set(ms)) != len(ms)
      or any(type(m) is not int or not 0 <= m <= l or m % 2 or (not m and l % 2) for m in ms)):
   raise ValueError(f'Invalid harmonic modes in tournament {M}')
  H=sp.Matrix(entries);word=ms*4
  if not all(entry.is_Integer for entry in H):
   raise ValueError(f'Expected integer block entries in tournament {M}')
  assert H.shape==(len(word),len(word)) and H.is_symmetric()
  assert all(H[:k,:k].det()>0 for k in range(1,len(word)+1))
  for i,m in enumerate(word):
   C=comb(2*l,l+m);trace+=sp.Rational(H[i,i]*(2 if m else 1),10**6*C)
   for j,n in enumerate(word):
    u=i//len(ms);v=j//len(ms)
    if u>=v:continue
    e=edges.index((u,v));c=sp.Rational(2*H[i,j],10**6*C)
    P[e]+=poly(c*sp.chebyshevt(m,X)*sp.chebyshevt(n,Y)*rotated(l,m,n,l%2))
    if m*n:Q[e]-=poly(c*sp.chebyshevu(m-1,X)*sp.chebyshevu(n-1,Y)*rotated(l,m,n,1-l%2))
 val=trace+sum(caps);print('sum',M,val,flush=True);assert val<0
 for e,(p,q,cap) in enumerate(zip(P,Q,caps)):
  h=poly(cap)-p;j=h**2-(1-X**2)*(1-Y**2)*q**2;j=poly(j)
  for f in [h,j]:
   assert all(all(not (a%2) for a in exp[:2]) for exp,_ in f.terms())
   if M>>e&1:f=poly(f.as_expr().xreplace({X:Y,Y:X}))
   check(f,r)

def check(p,r):
 b=bernstein(p,F(1));unit=2**30
 stack=[(b,0,-unit,unit,-unit,unit)];nodes=0;maxlev=0
 while stack:
  b,level,x0,x1,y0,y1=stack.pop();nodes+=1;maxlev=max(maxlev,level)
  if x1<0 or y1<0 or (y1-x0)*r.denominator<unit*r.numerator or b.min()>0: continue
  if level==75:raise ValueError(('failed',x0/unit,x1/unit,y0/unit,y1/unit,b.min()))
  k=level%3;a,c=split(b,k);mx=(x0+x1)//2;my=(y0+y1)//2
  stack.append((a,level+1,x0,mx if k==0 else x1,y0,my if k==1 else y1))
  stack.append((c,level+1,mx if k==0 else x0,x1,my if k==1 else y0,y1))
 print(nodes,maxlev,flush=True)
if __name__=='__main__':
    for mask in [0,5]:
        verify(mask,F(3,4))
