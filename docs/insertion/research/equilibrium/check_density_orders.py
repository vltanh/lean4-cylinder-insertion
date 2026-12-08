from itertools import combinations,product
from collections import Counter
E=list(combinations(range(4),2));W=((1,0,0),(0,1,0),(0,0,1),(-1,-1,-1))
def cross(x,y):return tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3]for i in range(3))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sign(x):return (x>0)-(x<0)
def ix(i,j):return E.index(tuple(sorted((i,j))))
stats=Counter()
for rank in product(range(6),repeat=6):
 vals=sorted(set(rank));count=len(vals)
 if vals!=list(range(count))or count<2:continue
 if rank.count(0)!=rank.count(count-1)or rank.count(0)!=1:continue
 if set(E[rank.index(0)])&set(E[rank.index(count-1)]):continue
 if not all(any(all(rank[e]>rank[f]for f in range(6)if f!=e and i in E[f])or all(rank[e]<rank[f]for f in range(6)if f!=e and i in E[f])for i in edge)for e,edge in enumerate(E)):continue
 for cut in range(1,count):
  if sum(r<cut for r in rank)!=3:continue
  v=[2*(r-cut)+1 for r in rank]
  F=[cross(W[i],tuple(sum(v[ix(i,j)]*W[j][l]for j in range(4)if j!=i)for l in range(3)))for i in range(4)]
  C={(i,j):sign(dot(F[i],W[j])) for i in range(4) for j in range(4) if i!=j};assert 0 not in C.values()
  variants=0
  for beta in product((-1,1),repeat=4):
   b={(i,j):beta[i]*C[i,j]for (i,j)in C}
   if any(max(b[i,j],b[j,i])<0 for i,j in E):continue
   variants+=1
   positive=[(e,i,j)for e,(i,j)in enumerate(E)if b[i,j]==b[j,i]==1]
   assert len(positive)==2 and len({i for e,i,j in positive}|{j for e,i,j in positive})==4
   alpha={k:sign(v[e])for e,i,j in positive for k in [i,j]}
   less={}
   for e,(i,j)in enumerate(E):
    if b[i,j]==b[j,i]:continue
    n,f=(i,j)if alpha[i]==sign(v[e])else(j,i)
    assert alpha[n]==sign(v[e])==-alpha[f]
    assert b[n,f]<0<b[f,n]
    assert f not in less
    less[f]=n
   chain=[0]
   for k in range(4):chain.append(less[chain[-1]])
   assert len(set(chain[:4]))==4 and chain[-1]==0
  assert variants==1
  stats[count]+=1
print('Admissible labeled strict/weak orders by number of levels:',sorted(stats.items()))
