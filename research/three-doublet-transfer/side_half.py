"""Shared log tangent of the half-side obtained from four positive half-excesses."""
from itertools import combinations
from fractions import Fraction
from functools import lru_cache
from math import factorial
from star import frame
@lru_cache(maxsize=None)
def logbounds():
 bounds=[]
 for t in (1,3,5,9,15,23,32,43,55,67,79,87):
  x0=Fraction(t*314159,18000000);x1=Fraction(t*314160,18000000)
  def sin(x,r):return sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(r+1))
  low=sin(x0,5)**16;high=sin(x1,4)**16
  assert 0<low<=high<=1
  a=b=0
  while high * (1<<(a+1)) <= 1:a+=1
  while low * (1<<b) < 1:b+=1
  bounds.append((t,a,b))
 return bounds
def half(shape,d):
 n=len(shape.split('-')[0]);_,orders=frame(shape,d);cs=[]
 edges=list(combinations(range(n),2))
 def K(edge):return 'hsK'+'_'.join(map(str,edge))
 for edge in edges:
  v=K(edge);cs.append(f'(declare-const {v} Real)')
 for tri in combinations(range(n),3):
  tag='_'.join(map(str,tri));angles=[]
  for i in tri:
   a,b=[j for j in tri if j!=i];u,s=orders[i][a];v,t=orders[i][b];lo,hi=sorted((u,v));X=f'(- z{i}_{hi} z{i}_{lo})'
   angles.append(X if s==t else f'(- 180 {X})')
  S='(+ '+' '.join(angles)+')'
  args=[f'(- {S} 180)']+[f'(- (+ 180 (* 2 {a})) {S})'for a in angles]
  L=[]
  for i,X in enumerate(args):
   z='hq'+tag+'_'+str(i);D='he'+tag+'_'+str(i);cs += [f'(declare-const {z} Real)',f'(declare-const {D} Real)',f'(assert (= {D} {X}))',f'(assert (> {D} 0))',f'(assert (>= {z} 0))'];L.append(z)
   for t,lo,hi in logbounds():
    cs.append(f'(assert (=> (and (>= {D} {2*t}) (<= {D} {360-2*t})) (<= {z} {hi})))')
    if lo:cs.append(f'(assert (=> (or (<= {D} {2*t}) (>= {D} {360-2*t})) (>= {z} {lo})))')
  for i in range(3):
   a,b=[j for j in range(3)if j!=i];v=K((tri[a],tri[b]));cs.append(f'(assert (= (* 2 {v}) (- (+ {L[0]} {L[i+1]}) {L[a+1]} {L[b+1]})))')
 return '\n'.join(cs)
