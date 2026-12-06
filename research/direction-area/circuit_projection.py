"""Couple scaled four-direction circuit projections to the shared angular heights."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import ceil, factorial, floor

@cache
def knots(step):
 out=[(0,0,0)]
 for a in range(step,90,step):
  x,y=F(314159*a,18000000),F(314160*a,18000000)
  def sn(v,k):return sum((-1)**h*v**(2*h+1)/factorial(2*h+1) for h in range(k+1))
  lo=floor(10000*sn(x,5));hi=ceil(10000*sn(y,4))
  out.extend([(a,lo,hi),(-a,-hi,-lo)])
 return sorted(out)
def coupling(s,d,q,step=30,full=False):
 ty,ss=s.split('-');n=len(ty);ee=list(combinations(range(n),2));sets=list(combinations(q,2));alltri=sorted(sum(1<<j for j in c) for c in combinations(range(n),3))
 def chi(v):
  return 1-2*((d>>alltri.index(sum(1<<a for a in v)))&1)
 orient={i:(-1)**k*chi([j for j in q if j!=i]) for k,i in enumerate(q)}
 groups=[];base=0
 for t in ty:
  num=1 if t=='3' else 2;groups.append(list(range(base,base+num)));base+=num
 fg=[(i,f) for i in q for f in groups[i]];out=[];pre='cs'+''.join(map(str,q))+'_'
 def ns(k):return str(k) if k>=0 else '(- '+str(-k)+')'
 def var(k):out.append(f'(declare-const {k} Real)');return k
 def ass(e):out.append(f'(assert {e})')
 w={};ys={}
 for a,b in sets:
  e=ee.index((a,b));we=w[a,b]=var(pre+'w'+str(e));ass(f'(>= {we} 1)')
  rel=int(ss[e]);r,sg=divmod(rel,2)
  for i,f in fg:
   if not full and i not in (a,b):continue
   y=ys[a,b,f]=var(f'{pre}y{e}_{f}');ass(f'(and (<= {y} {we})(>= {y} (- {we})))')
   if i not in (a,b):continue
   h=f'h{f}_{e}'
   for t,lo,hi in knots(step):
    ass(f'(=> (>= {h} {ns(t)}) (>= (* 10000 {y}) (* {ns(lo)} {we})))')
    ass(f'(=> (<= {h} {ns(t)}) (<= (* 10000 {y}) (* {ns(hi)} {we})))')
  for j,f in enumerate(groups[a]):
   for k,g in enumerate(groups[b]):
    sign=(1-2*sg)*(-1 if (r==1 and j)or(r==2 and k) else 1)
    p,y=ys[a,b,f],ys[a,b,g]
    if sign<0:p,y=y,p
    ass(f'(>= (* 200 (- {p} {y})) (* 153 {we}))')
 for i in q:
  for v,f in fg:
   if not full and i!=v:continue
   terms=[]
   for j in q:
    if i==j:continue
    a,b=sorted((i,j));sign=orient[i]*orient[j]*(1 if i<j else -1);s1=ys[a,b,f]
    terms.append(s1 if sign>0 else f'(- {s1})')
   ass('(= (+ '+' '.join(terms)+') 0)')
 return '\n'.join(out)

def constraints(shape, word, step=30, full=False):
    if len(shape.split('-')[0]) != 6:
        raise ValueError('expected six direction groups')
    return '\n'.join(coupling(shape, word, (0,1,2,i), step, full) for i in (3,4,5))
