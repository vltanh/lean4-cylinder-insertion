from orders import E,F
import sympy as s
p,q,r=s.symbols('p q r');X=[0,p,q,q,p,1]
Y=[1,1,r,r] # reciprocal radial reactions
b={};a=[0]*6
for i,K in enumerate(F):
 for e in K:
  b[i,e]=s.expand(s.prod(X[e]-X[h] for h in K if e!=h));a[e]+=Y[i]*b[i,e]
a=list(map(s.factor,a));
u=[s.Poly(sum((X[e]-X[h])*s.prod(a[g] for g in range(6) if g not in (e,h)) for h in range(6) if e!=h),p,q,r,domain=s.QQ) for e in range(6)]
common=s.gcd_list([u0.as_expr() for u0 in u]);u=[s.cancel(t.as_expr()/common) for t in u];
h=[sum(u[e]**2*b[i,e] for e in F[i])*Y[i]**2 for i in range(4)]
G=[]
for e,face in enumerate(E):
 g=0
 for i in face:
  n,t=[z for z in F[i] if z!=e]
  g+=Y[i]*(u[e]**2*(2*X[e]-X[n]-X[t])+(u[t]**2-u[n]**2)*(X[n]-X[t]))
 G.append(g)
eq=[]
def strip(z):
 if z==0:return 0
 out=1
 for v,k in s.factor_list(z)[1]:
  if any(s.rem(f,v,p,q,r)==0 for f in a+u+[r,p,q,1-p,1-q,q-p]):continue
  out*=v
 return s.Poly(out,p,q,r).monic().as_expr()
for i in range(4):
 for j in range(i):
  v=strip(s.expand(h[i]-h[j]))
  if v!=0 and v not in eq:eq.append(v)
for j in range(1,6):
 for k in range(j):
  v=strip(s.expand(G[j]*u[k]-G[k]*u[j]))
  if v!=0 and v not in eq:eq.append(v)
eq.sort(key=lambda f:s.Poly(f,p,q,r).total_degree());assert len(eq)==7

a,b=s.symbols("a b")
subs={p:r*a/(1+r*a),q:r*b/(1+r*b)}
vals=[]
for v in eq:
 pol=s.Poly(v,p,q)
 m,n=pol.degree(p),pol.degree(q)
 z=sum(coef*(r*a)**j*(r*b)**k*(1+r*a)**(m-j)*(1+r*b)**(n-k) for (j,k),coef in pol.terms())
 factors=s.factor_list(z)[1]

 foo=s.prod(t for t,k in factors if t not in [r,1+r*a,1+r*b])
 vals.append(foo)

v=vals
good=[a,b,r,1-a,b-1,1+a,1+b,b-a]
eq=[]
for j in range(len(v)):
 for k in range(j):
  t=s.resultant(v[j],v[k],r)
  if t==0:continue
  ff=s.factor_list(t)[1];res=s.prod(f for f,k in ff if not any(s.rem(g,f,a,b)==0 for g in good))
  pol=s.Poly(res,a,b).monic().as_expr()
  if pol not in eq:eq.append(pol)

basis=s.groebner(eq,b,a,order='lex')
impossible=a**4*(a-1)**4*(a+1)**6*(a+3)*(a**2+6*a+1)
assert basis.reduce(impossible)[1]==0
print('Verified half-turn-invariant four-level assignment with arbitrary paired reactions')
