import sys,itertools,math
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'three-doublets'))
from z3replay import solve
from time import monotonic
edges=list(itertools.combinations(range(4),2))
def tour():
 out=[];seen=set()
 for M in range(64):
  if M in seen:continue
  out.append(M)
  win=[e[0 if M>>k&1 else 1] for k,e in enumerate(edges)]
  for perm in itertools.permutations(range(4)):
   mask=0
   for w,e in zip(win,edges):
    a,b=sorted((perm[e[0]],perm[e[1]]));mask|=int(perm[w]==a)<<edges.index((a,b))
   seen.add(mask)
 return out

def form(M,steps,timeout,delta=F(153,200)):
 out=[f'(set-option :timeout {timeout})','(set-logic QF_LRA)']
 def ass(x):out.append('(assert '+x+')')
 def n(x):out.append(f'(declare-const {x} Real)');ass(f'(>= {x} 0)');return x
 def sm(ls):return '(+ '+' '.join(ls)+')'
 def lin(c,s,w):return f'(* {c.numerator} {s})' if c.denominator==1 else f'(* (/ {c.numerator} {c.denominator}) {s})'
 w={e:n('w%d%d'%e) for e in edges};B={};C={}
 for v in w.values():ass(f'(> {v} 0)')
 ass(f'(= {sm(list(w.values()))} 1)')
 for i in range(4):
  for j in range(4):
   if i==j:continue
   b=B[i,j]=n(f'b{i}{j}');c=C[i,j]=n(f'c{i}{j}');wei=w[tuple(sorted((i,j)))];lower=[]
   for k in range(steps+1):
    t=F(k,steps);x=(1-t*t)/(1+t*t);y=2*t/(1+t*t)
    h=sm([lin(x,b,0),lin(y,c,0)])
    ass(f'(<= {h} {wei})')
   # On each arc, chord plane based on exact sine/cosine of both endpoints.
   for k in range(steps):
    u=F(k,steps);v=F(k+1,steps);xx=1-u*v;yy=u+v;zz=1+u*v
    h=sm([lin(xx,b,0),lin(yy,c,0)])
    lower.append(f'(>= {h} {lin(zz,wei,0)})')
   ass('(or '+' '.join(lower)+')')
  for D in [B,C]:
   t=[D[i,j] for j in range(4) if i!=j]
   ass('(or '+' '.join(f'(= {t[k]} {sm([t[(k+1)%3],t[(k+2)%3]])})' for k in range(3))+')')
 for k,(i,j) in enumerate(edges):
  a,b=(i,j) if M>>k&1 else (j,i)
  ass(f'(>= (- {B[a,b]} {B[b,a]}) {lin(delta,w[i,j],0)})')
 return '\n'.join(out+['(check-sat)'])
if __name__=='__main__':
    assert tour()==[0,2,4,5]
    for mask in [2,4]:
        result=solve(form(mask,3,0,F(3,4)))
        print('Tournament',mask,result,flush=True)
        if result != 'unsat':
            raise ValueError('circuit exclusion failed')
