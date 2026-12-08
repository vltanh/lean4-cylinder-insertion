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


@lru_cache(maxsize=1)
def tangent_knots():
    """Enclose -16 log_2(tan(theta/2)) at first-quadrant side knots."""
    bounds = []
    for theta in range(4, 90, 4):
        a = Fraction(theta * 314159, 36000000)
        b = Fraction(theta * 314160, 36000000)

        def sine(x, terms):
            return sum((-1)**j * x**(2*j+1) / factorial(2*j+1) for j in range(terms))

        def cosine(x, terms):
            return sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(terms))

        lower = (sine(a, 6) / cosine(a, 9))**16
        upper = (sine(b, 5) / cosine(b, 10))**16
        if not 0 < lower <= upper < 1:
            raise ValueError('Invalid half-side tangent enclosure')
        lo = hi = 0
        while upper * 2**(lo+1) <= 1:
            lo += 1
        while lower * 2**hi < 1:
            hi += 1
        bounds.append((theta, lo, hi))
    return bounds


def link_side_metrics(n):
    """Constrain each side angle, log sine and log tangent to describe the same arc."""
    clauses = []
    for i, j in combinations(range(n), 2):
        angle, tangent, sine = f'side{i}{j}', f'hsK{i}_{j}', f'mL{i}_{j}'
        absolute = f'(ite (>= {tangent} 0) {tangent} (- {tangent}))'
        clauses.extend([
            f'(assert (<= {sine} {absolute}))',
            f'(assert (>= (+ {sine} 16) {tangent}))',
            f'(assert (>= (+ {sine} 16) (- {tangent})))',
            f'(assert (=> (<= {angle} 90) (>= {tangent} 0)))',
            f'(assert (=> (>= {angle} 90) (<= {tangent} 0)))',
        ])
        for theta, lo, hi in tangent_knots():
            supplement = 180 - theta
            clauses.extend([
                f'(assert (=> (<= {angle} {theta}) (>= {tangent} {lo})))',
                f'(assert (=> (>= {angle} {theta}) (<= {tangent} {hi})))',
                f'(assert (=> (<= {angle} {supplement}) (>= {tangent} (- {hi}))))',
                f'(assert (=> (>= {angle} {supplement}) (<= {tangent} (- {lo}))))',
            ])
    return '\n'.join(clauses)
