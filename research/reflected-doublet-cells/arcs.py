"""Exclude common intersections of permitted azimuths for a fourth antipodal pair."""
from itertools import product,combinations
from fractions import Fraction as F
from functools import lru_cache
from split_graph import sb
from star import frame


@lru_cache(None)
def radii():
    low=[];high=[]
    for a in range(15):
        vals=[v for v in range(42)if sb(90-v)[0]-sb(a)[1]>F(3,4)]
        if vals:low.append((a,max(vals)))
    for a in range(49,91):
        vals=[v for v in range(15)if sb(a)[0]-sb(v)[1]>F(3,4)]
        if vals:high.append((a,max(vals)))
    return low,high

def constraints(shape,word):
    types,tags=shape.split('-');n=len(types);groups=[];cnt=0
    for t in types:
        nfeet=1 if t=='3'else 2;groups.append(list(range(cnt,cnt+nfeet)));cnt+=nfeet
    corrected=[i for i in range(n)if len(groups[i])==2]
    if len(corrected)<3:return ''
    ix={ij:e for e,ij in enumerate(combinations(range(n),2))};_,orders=frame(shape,word)
    out=[];known={}
    def wide(i):
        if types[i]=='2':return 'true'
        u,v=groups[i];z=f'(- a{u} a{v})'
        return f'(or (and (>= {z} 140)(<= {z} 220))(and (>= {z} (- 220))(<= {z} (- 140))))'
    def num(v):return str(v)if v>=0 else f'(- {-v})'
    def source(i,v):
        if (i,v) in known:return known[i,v]
        ray=f'z{i}_{orders[i][v][0]}';u,w=groups[i];z=f'(- (/ (+ a{u} a{w}) 2) {ray})';h=f'acH{i}_{v}';r=f'acR{i}_{v}'
        regions=[]
        for k in range(-2,4):
            f=f'(- {num((k+1)*90)} {z})'if k%2 else f'(- {z} {num(k*90)})';regions.append(f'(= {h} {f})')
        out.extend([f'(declare-const {h} Real)',f'(declare-const {r} Real)',f'(assert (and (<= 0 {h})(<= {h} 90)(or '+' '.join(regions)+')))',f'(assert (and (>= {r} 0)(<= {r} 42)))'])
        lo,hi=radii()
        for a,b in lo:out.append(f'(assert (=> (<= {h} {a}) (>= {r} {b})))')
        for a,b in hi:out.append(f'(assert (=> (>= {h} {a}) (>= {r} {b})))')
        known[i,v]=h,r;return h,r
    for tri in combinations(corrected,3):
        ws=[]
        for i,j in combinations(tri,2):
            role=int(tags[ix[i,j]])//2
            ws.extend([wide(j if role==1 else i)] if role else [wide(i),wide(j)])
        outer=[f'(not {t})'for t in sorted(set(ws))if t!='true']
        for v in range(n):
            if v in tri:continue
            vals=[source(i,v)for i in tri]
            for kinds in product((0,1),repeat=3):
                guards=outer+[f'({">" if c==0 else "<"} {h} {14 if c==0 else 49})'for (h,r),c in zip(vals,kinds)]
                for j,k in product([-1,0,1],repeat=2):
                    centers=[f'(+ z{v}_{orders[v][i][0]} {num(90*c+180*shift)})'for i,c,shift in zip(tri,kinds,[0,j,k])]
                    bad=guards.copy()
                    for a,b in combinations(range(3),2):
                        rr=f'(+ {vals[a][1]} {vals[b][1]})';gap=f'(- {centers[a]} {centers[b]})'
                        bad.extend([f'(> {gap} {rr})',f'(< {gap} (- {rr}))'])
                    out.append('(assert (or '+' '.join(bad)+'))')
    return '\n'.join(out)
