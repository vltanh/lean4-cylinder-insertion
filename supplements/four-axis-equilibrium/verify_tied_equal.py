"""Exact rational elimination for equal reactions and duplicated smallest/largest densities."""
from itertools import permutations
from orders import E,F,O
import sympy as s
p,q=s.symbols('p q')
def canonical(o):
 levels=dict(zip(o,[0,0,1,2,3,3]))
 return min(tuple(levels[E.index(tuple(sorted((a[i],a[j]))))] for i,j in E) for a in permutations(range(4)))
def representative(o,second):
 X=dict(zip(o,[0,0,p,q,1,1]))
 b={};A=[s.S.Zero]*6
 for i,K in enumerate(F):
  for e in K:
   b[i,e]=s.expand(s.prod(X[e]-X[h] for h in K if h!=e));A[e]+=b[i,e]
 # Common positive factor between these A and the normalized A in the proof is omitted.
 U=[s.Poly(sum((X[e]-X[h])*s.prod(A[g] for g in range(6) if g not in (e,h)) for h in range(6) if e!=h),p,q,domain=s.QQ) for e in range(6)]
 common=s.gcd_list([u.as_expr() for u in U])
 # At a solution the six edge lengths are positive, so their common factor is nonzero.
 U=[s.cancel(u.as_expr()/common) for u in U]
 H=[sum(U[e]**2*b[i,e] for e in K) for i,K in enumerate(F)]
 tied=[i for i,K in enumerate(F) if len(set(X[e] for e in K))==2]
 assert len(tied)==2
 def linear_norm(i):
  K=F[i];e=next(e for e in K if all(X[e]!=X[h] for h in K if e!=h));h=next(h for h in K if h!=e)
  return (X[e]-X[h])*U[e]
 v,w=map(linear_norm,tied);other=[i for i in range(4) if i not in tied]
 for Y in (v+w,v-w):
  # Equal radial reactions and unit feet require H_0=H_1=H_2=H_3,
  # and the equation between the two tied faces is Y=0 on one of these two branches.
  for y,k in s.factor_list(Y)[1]:
   if any(s.rem(a,y,p,q)==0 for a in A+[p,q,1-p,1-q,q-p]): continue
   Hdiff=[s.Poly(H[i]-H[tied[0]],p,q).as_expr() for i in other]
   projected=[s.resultant(y,s.rem(h,y,p,q),q) for h in Hdiff]
   gcd=s.gcd(*projected)
   factors=[s.Poly(h,p).monic().as_expr() for h,k in s.factor_list(gcd)[1]]
   pos=[p,p-1,p+1,p**2-p+1,p**2+p+1,3*p**4+4*p**3-4*p**2+4]
   # These are nonzero on 0<p<1, including the quartic with 4(1-p²)>0.
   extra=3*p**4-2*p**3+2*p**2+2*p-1
   accepted={s.Poly(f,p).monic().as_expr() for f in pos}
   if second:accepted.add(s.Poly(extra,p).monic().as_expr())
   assert set(factors)<=accepted
   if s.Poly(extra,p).monic().as_expr() in factors:
    test=s.groebner([s.rem(h,extra,p,q) for h in [y,*Hdiff]]+[extra],q,p,order='lex')
    relation=2*q-(3*p**3+p**2+p+5)
    assert test.reduce(relation)[1]==0 # q>5/2 for p>0, contradicting q<1.
orders=sorted(O)
assert canonical(orders[0])==canonical(orders[1])==canonical(orders[3])!=canonical(orders[2])
representative(orders[0],False);representative(orders[2],True)
print('All four equal-reaction K4 order endpoints with tied extremes are excluded over the reals.')
