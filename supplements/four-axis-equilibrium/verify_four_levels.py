from orders import *
import sympy as s,sys
p,q=s.symbols('p q');case=int(sys.argv[1]);assert case in [1,2];ranks=[(0,0,2,3,1,3),(0,0,2,2,1,3),(0,1,2,2,1,3)][case];X=[(0,p,q,1)[j] for j in ranks]
b={};a=[0]*6
for i,K in enumerate(F):
 for e in K:
  b[i,e]=s.expand(s.prod(X[e]-X[h] for h in K if e!=h));a[e]+=b[i,e]
u=[s.Poly(sum((X[e]-X[h])*s.prod(a[g] for g in range(6) if g not in (e,h)) for h in range(6) if e!=h),p,q,domain=s.QQ) for e in range(6)]
common=s.gcd_list([u0.as_expr() for u0 in u]);u=[s.cancel(t.as_expr()/common) for t in u];h=[sum(u[e]**2*b[i,e] for e in F[i]) for i in range(4)]
G=[]
for e,face in enumerate(E):
 g=0
 for i in face:
  r,t=[z for z in F[i] if z!=e]
  g+=u[e]**2*(2*X[e]-X[r]-X[t])+(u[t]**2-u[r]**2)*(X[r]-X[t])
 G.append(g)
eq=[]
def strip(z):
 if z==0:return 0
 out=1
 for v,k in s.factor_list(z)[1]:
  if any(s.rem(f,v,p,q)==0 for f in a+u+[p,q,1-p,1-q,q-p]):continue
  out*=v
 return s.Poly(out,p,q).monic().as_expr()
for i in range(4):
 for j in range(i):
  v=strip(s.expand(h[i]-h[j]))
  if v!=0 and v not in eq:eq.append(v)
for j in range(1,6):
 for k in range(j):
  v=strip(s.expand(G[j]*u[k]-G[k]*u[j]))
  if v!=0 and v not in eq:eq.append(v)
eq.sort(key=lambda f:s.Poly(f,p,q).total_degree());print('ranks',ranks,'# equations',len(eq),[s.Poly(f,p,q).total_degree() for f in eq],flush=True)
if case==1:
 base=eq[0]
 for y,k in s.factor_list(base)[1]:
  proj=0
  for z in eq[1:]:
   zz=s.rem(z,y,p,q)
   if zz==0:continue
   v=s.resultant(y,zz,q)
   if v==0:continue
   proj=s.gcd(proj,v)
   fac=s.factor_list(proj)[1]
   known=[p,p-1,p+1,p**2+p+1]
   good={s.Poly(z,p).monic().as_expr() for z in known}
   if {s.Poly(z,p).monic().as_expr() for z,k in fac}<=good:break
  else:raise ValueError('incomplete elimination')
else:
 gb=s.groebner(eq,q,p,order='lex')
 assert gb.reduce(p+q-1)[1]==0 and gb.reduce(p**2*(1-p)**2-s.Rational(1,16))[1]==0
 # 0<p<q<1 makes p(1-p)=1/4 possible only at p=q=1/2.
print('Verified four-level equal-reaction endpoint family',case)
