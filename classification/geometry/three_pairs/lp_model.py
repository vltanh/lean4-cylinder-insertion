from itertools import combinations,product
from math import isqrt

def rows(model,full=False):
    ty,sg=model.split('-');ty=list(map(int,ty));codes=list(map(int,sg));n=len(ty);edges=list(combinations(range(n),2));na=len(edges);groups=[];nv=0
    for t in ty:
        m=1 if t==3 else 2;groups.append(list(range(nv,nv+m)));nv+=m
    group=[i for i,g in enumerate(groups)for v in g]; idx={edge:i for i,edge in enumerate(edges)}
    y={};count=na
    for e,(i,j) in enumerate(edges):
        for v in range(nv):
            if full or group[v] in (i,j):y[e,v]=count;count+=1
    rows=[];rhs=[]
    def add(items,b=0):
        d={}
        for i,x in items:d[i]=d.get(i,0)+x
        rows.append(d);rhs.append(b)
    def ar(i,j):return idx[min(i,j),max(i,j)]
    for e in range(na):add([(e,-1)],-1)
    cuts=set()
    for l in range(1,1<<(n-1)):
        cut=tuple(e for e,(i,j) in enumerate(edges)if (l>>i^l>>j)&1)
        if len(cut)<2:continue
        for e in cut:add([(w,1 if w==e else -1) for w in cut])
    for v in range(nv):
        active=range(n) if full else [group[v]]
        for i in active:
            for sign in (-1,1):add([(y[ar(i,j),v],sign if i<j else -sign) for j in range(n)if j!=i])
        if not full:
            i=group[v];rest=[j for j in range(n)if j!=i];
            for m in range(1,1<<(len(rest)-1)):
                a={g for j,g in enumerate(rest)if m>>j&1};b=set(rest)-a
                for sign in (-1,1):add([(y[ar(i,j),v],sign if i<j else -sign)for j in a]+[(ar(j,k),-1)for j in a for k in b])
    for e,(i,j) in enumerate(edges):
        for v in range(nv):
            if (e,v) not in y:continue
            for f in (-1,1):add([(y[e,v],f),(e,-1)])
        for k,g in enumerate(groups):
            if len(g)!=2 or (e,g[0])not in y:continue
            a,b=g;cost=(708,-170,-889)[ty[k]]
            for u,v in [(1,1),(1,2),(2,1)]:
                rad=(u*u+v*v)*10**6+2*u*v*1000*cost;z=isqrt(rad);up=z+(z*z<rad)
                for f in (-1,1):add([(y[e,a],1000*u*f),(y[e,b],1000*v*f),(e,-up)])
        if full:
            for a,b in combinations(range(nv),2):
                if group[a]==group[b]:continue
                for f in (-1,1):add([(y[e,a],1000*f),(y[e,b],1000*f),(e,-1848)])
        tag=codes[e]//2;sgn=1 if codes[e]%2==0 else -1
        for p,a in enumerate(groups[i]):
            for q,b in enumerate(groups[j]):
                s=sgn*(-1 if (tag==1 and p) or (tag==2 and q) else 1)
                add([(e,765),(y[e,a],-1000*s),(y[e,b],1000*s)])
    return rows,rhs,count
