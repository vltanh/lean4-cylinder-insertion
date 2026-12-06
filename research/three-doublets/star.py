"""Exact necessary local inequalities for tangent feet at a six-direction frame."""
from itertools import combinations,product
from functools import cmp_to_key,lru_cache
def frame(model,mask):
    ty,ss=model.split('-')
    n=len(ty);edges=tuple(combinations(range(n),2));trip=sorted(sum(1<<j for j in t)for t in combinations(range(n),3))
    ts=list(map(int,ty))
    sg=list(map(int,ss))
    def chi(i,j,k):
        bit=trip.index((1<<i)|(1<<j)|(1<<k))
        return (-1)**(((mask>>bit)&1)+(i>j)+(i>k)+(j>k))
    orders=[]; keys=[]
    for i in range(n):
        js=[j for j in range(n)if i!=j];first=js[0]
        def det(j,k):
            return (1 if i<j else -1)*(1 if i<k else -1)*chi(i,j,k)
        flip={j:(1 if j==first else det(first,j))for j in js}
        def cmp(j,k):
            return 0 if j==k else -flip[j]*flip[k]*det(j,k)
        js=[first]+sorted(js[1:],key=cmp_to_key(cmp))
        order={}; ranges=[]
        for l,j in enumerate(js):
            e=edges.index(tuple(sorted((i,j))))
            a,b=edges[e]
            z=sg[e]//2;f=(1-2*(sg[e]&1))*(1 if a==i else -1)*flip[j]
            outer=z==(1 if a==i else 2)
            order[j]=(l,flip[j]*(1 if a==i else -1))
            for_end=[]
            for x in range(1 if ts[i]==3 else 2):
                if z:
                    if outer:
                        upper=59
                        lo,hi=(0,upper)if f*(-1)**x==1 else(180-upper,180)
                    else:lo,hi=76,104
                else:
                    upper=(100,84,59,104)[ts[j]]
                    lo,hi=(0,upper)if f==1 else(180-upper,180)
                for_end.append((lo,hi))
            ranges.append(tuple(for_end))
        keys.append((ts[i],tuple(ranges)))
        orders.append(order)
    return keys,orders

def add(mat,i,j,b):
    # x[j]-x[i] <= b
    if b<mat[i][j]: mat[i][j]=b
def close(matrix):
    n=len(matrix)
    for k in range(n):
        row=matrix[k]
        for i,r in enumerate(matrix):
            d=r[k]
            for j in range(n):
                if r[j]>d+row[j]:r[j]=d+row[j]
        if matrix[k][k]<0:return False
    return all(matrix[i][i]>=0 for i in range(n))
def angle_bounds(m,r,foot,sector,lo,hi,W):
    # Against ray r at its coordinate in the initial semicircle.
    if sector<r: add(m,foot,r,hi);add(m,r,foot,-lo)
    elif sector<r+W: add(m,r,foot,hi);add(m,foot,r,-lo)
    else: add(m,foot,r,hi-360);add(m,r,foot,360-lo)
def forms(key):
    typ,ranges=key;W=len(ranges);size=len(ranges[0]);n=W+size
    m=[[0 if i==j else 2000 for j in range(n)]for i in range(n)]
    for j in range(W-1):add(m,j+1,j,0)
    add(m,0,W-1,180)
    def place(mat,x,sector):
        s=sector%W;shift=180*(sector//W);foot=W+x
        add(mat,foot,s,-shift)
        add(mat,(s+1)%W,foot,shift+180*(s==W-1))
        for r,limits in enumerate(ranges):angle_bounds(mat,r,foot,sector,*limits[x],W)
    single=[]
    for x in range(size):
        viable=[]
        for sec in range(2*W):
            mat=[r.copy()for r in m];place(mat,x,sec)
            if close(mat):viable.append((sec,mat))
        single.append(viable)
    out=set()
    for combo in product(*single):
        mat=[[min(s[1][i][j] for s in combo)for j in range(n)]for i in range(n)]
        dirs=range(2)if size==2 else [0]
        for rev in dirs:
            mat2=[r.copy()for r in mat]
            if size==2:
                u,v=W+rev,W+1-rev;lo=(45,99,152)[typ]
                add(mat2,u,v,360-lo);add(mat2,v,u,-lo)
            if close(mat2):
                out.add(tuple(mat2[i][j]for i in range(W)for j in range(W)))
    # Keep maximal domain alternatives.
    return tuple(sorted(x for x in out if not any(x!=y and all(a<=b for a,b in zip(x,y)) for y in out)))
local=lru_cache(maxsize=20000)(forms)
@lru_cache(maxsize=20000)
def available(key):
    typ,ranges=key;W=len(ranges);size=len(ranges[0]);n=W+1
    m=[[0 if i==j else 2000 for j in range(n)]for i in range(n)]
    for j in range(W-1):add(m,j+1,j,0)
    add(m,0,W-1,180)
    opts=[]
    for x in range(size):
        viable=[]
        for sector in range(2*W):
            mat=[r.copy()for r in m]
            s=sector%W;shift=180*(sector//W);foot=W
            add(mat,foot,s,-shift)
            add(mat,(s+1)%W,foot,shift+180*(s==W-1))
            for r,limits in enumerate(ranges):angle_bounds(mat,r,foot,sector,*limits[x],W)
            if close(mat):viable.append(sector)
        opts.append(viable)
    return opts
