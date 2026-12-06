from star import frame,local as regions,available
from pathlib import Path
import json
WEIGHTS=json.loads((Path(__file__).parent/"fine_weights.json").read_text())
from functools import cmp_to_key
from itertools import combinations
from z3replay import solve
def formula(model,D,timeout=0):
 keys,orders=frame(model,D)
 n=len(model.split('-')[0]);W=n-1;C=2*W;edges=tuple(combinations(range(n),2));index={p:i for i,p in enumerate(edges)}
 triples=sorted(sum(1<<j for j in t)for t in combinations(range(n),3));ix={k:j for j,k in enumerate(triples)}
 def chi(i,j,k):return (-1)**(((D>>ix[(1<<i)|(1<<j)|(1<<k)])&1)+(i>j)+(i>k)+(j>k))
 normals=[];pos=[]
 for i in range(n):
  J=[j for j in range(n)if j!=i];f=J[0]
  def det(j,k):return (1 if i<j else -1)*(1 if i<k else -1)*chi(i,j,k)
  sg={j:(1 if j==f else det(f,j))for j in J}
  def cmp(j,k):return 0 if j==k else -sg[j]*sg[k]*det(j,k)
  L=[f]+sorted(J[1:],key=cmp_to_key(cmp))
  ns=[(index[tuple(sorted((i,j)))],sg[j])for j in L];ns += [(e,-o)for e,o in ns]
  normals.append(ns);pos.append({e:k for k,(e,o)in enumerate(ns)if o==1})

 ty,ss=model.split('-');ty=list(map(int,ty));sg=list(map(int,ss));g=[];nv=0;cs=[f'(set-option :timeout {timeout})','(set-logic QF_LRA)']
 def var(t):cs.append(f'(declare-fun {t} () Real)');return t
 def ass(e):cs.append(f'(assert {e})')
 def num(x):return str(x)if x>=0 else f'(- {-x})'
 Z=[];hs=[];vs=[]
 for i,t in enumerate(ty):
  X=[var(f'z{i}_{k}')for k in range(C+1)];Z.append(X)
  ass(f'(= {X[0]} 0)');ass(f'(= {X[W]} 180)')
  for k in range(W):ass(f'(<= {X[k]} {X[k+1]})')
  for k in range(W+1,C+1):ass(f'(= {X[k]} (+ {X[k-W]} 180))')
  h=1 if t==3 else 2;grp=[];g.append(grp)
  for j in range(h):
   v=nv;nv+=1;grp.append(v);a=var('a'+str(v));vs.append(a);H={e:var(f'h{v}_{e}')for e in pos[i]};hs.append(H)
   for other,(rad,orient)in orders[i].items():
    e=index[tuple(sorted((i,other)))];di=H[e];d0,d1=keys[i][1][rad][len(grp)-1]
    hh=di if normals[i][rad][1]==1 else f'(- {di})'
    ass(f'(and (<= {num(90-d1)} {hh})(<= {hh} {num(90-d0)}))')
   for hh in H.values():ass(f'(and (<= (- 90) {hh}) (<= {hh} 90))')
   cases=[]
   for k in range(C):
    if k not in available(keys[i])[len(grp)-1]: continue
    cond=[f'(<= {X[k]} {a})',f'(<= {a} {X[k+1]})']
    for e,b in pos[i].items():
     s=1 if (k-b)%C<W else -1;c=(360*int(k<b) if s==1 else 360*int(k>=b))
     delta=f'(- {X[b]} {a})'if s==1 else f'(- {a} {X[b]})'
     cond+=[f'(= {H[e]} (+ {num(90-c)} {delta}))']
    cases.append('(and '+' '.join(cond)+')')
   ass('(or '+' '.join(cases)+')')
  if h==2:
   a,b=[vs[j]for j in grp];lo=(45,99,152)[t];hi=360-lo
   ass(f'(or (and (<= {lo} (- {a} {b}))(<= (- {a} {b}) {hi})) (and (<= {lo} (- {b} {a}))(<= (- {b} {a}) {hi})))')
 for i,group in enumerate(g):
  if len(group)==1:continue
  u,v=group;bound=180-(45,99,152)[ty[i]]
  for j,(rad,orient) in orders[i].items():
   e=index[tuple(sorted((i,j)))];r=sg[e]//2;s=(1-2*(sg[e]&1))*(1 if i<j else -1)
   ass(f'(and (<= {num(-bound)} (+ {hs[u][e]} {hs[v][e]}))(<= (+ {hs[u][e]} {hs[v][e]}) {bound}))')
   if r==(1 if i<j else 2):ass(f'(>= (* {num(s)} (- {hs[u][e]} {hs[v][e]})) 99)')
 def ang(i,j,k):
  a=next(l for l,v in enumerate(normals[i])if v==(index[tuple(sorted((i,j)))],1 if i<j else -1))
  b=next(l for l,v in enumerate(normals[i])if v==(index[tuple(sorted((i,k)))],1 if i<k else -1))
  a,b=sorted((a,b));x=f'(- {Z[i][b]} {Z[i][a]})'
  return x if b-a<=W else f'(- 360 {x})'
 for i,j,k in combinations(range(n),3):
  a,b,c=ang(i,j,k),ang(j,i,k),ang(k,i,j)
  ass(f'(>= (+ {a} {b} {c}) 180)')
  for u,v,w in [(a,b,c),(a,c,b),(b,c,a)]:ass(f'(<= (- (+ {u} {v}) {w}) 180)')
 for t in range(n):
  fs=regions(keys[t])
  if not fs:return '(set-logic QF_LRA)\n(assert false)\n(check-sat)'
  def cs1(f):
   return {f'(<= (- {Z[t][k]} {Z[t][j]}) {num(f[j*W+k])})'for j in range(W)for k in range(W)if j!=k}
  opts=[cs1(f)for f in fs];common=set.intersection(*opts)
  for cl in sorted(common):ass(cl)
  if len(fs)>1:ass('(or '+' '.join('(and '+' '.join(sorted(op-common))+')'for op in opts)+')')
 for e,(i,j)in enumerate(edges):
  r=sg[e]//2;f=1-2*(sg[e]&1)
  for x,p in enumerate(g[i]):
   for y,q in enumerate(g[j]):
    s=f*(-1 if(r==1 and x)or(r==2 and y)else 1)
    for k,l,M in WEIGHTS:
     ass(f'(>= (- (* {num(s*k)} {hs[p][e]}) (* {num(s*l)} {hs[q][e]})) {num(90*(k+l)-M)})')
 return '\n'.join(cs+['(check-sat)'])
