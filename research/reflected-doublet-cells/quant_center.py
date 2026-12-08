"""Quantitative four-antipodal constraints on original and centered feet."""
from itertools import combinations
from centering import constraints as centered
from split_graph import sb
from star import frame
from fractions import Fraction as F


def constraints(shape,word):
    bare=centered(shape,role_dependent=True);types=shape.split('-')[0]
    groups=[];n=len(types);count=0
    for t in types:
        size=1 if t=='3' else 2;groups.append(list(range(count,count+size)));count+=size
    edges=list(combinations(range(n),2));_,order=frame(shape,word)
    out=[];cache={}
    def ht(i,idx,j):
        if (i,idx,j) in cache:return cache[i,idx,j]
        e=edges.index(tuple(sorted((i,j))));name=f'qc{i}_{idx+1}_{j}'
        if idx!=-1:
            u=groups[i][idx];h=f'h{u}_{e}';v=f'(ite (>= {h} 0) {h} (- {h}))'
            cache[i,idx,j]=v;return v
        ray=f'z{i}_{order[i][j][0]}';u,v=groups[i];expr=f'(- (/ (+ a{u} a{v}) 2) {ray})'
        def num(k):return str(k)if k>=0 else f'(- {-k})'
        forms=[]
        for k in range(-2,4):
            fp=f'(- {num((k+1)*90)} {expr})' if k%2 else f'(- {expr} {num(k*90)})'
            forms.append(f'(= {name} {fp})')
        out.append(f'(declare-const {name} Real)')
        out.append(f'(assert (and (<= 0 {name}) (<= {name} 90) (or '+' '.join(forms)+')))')
        cache[i,idx,j]=name;return name
    cut=[]
    for a in range(50,91,5):
        bb=[b for b in range(0,26,5)if sb(a)[0]-sb(b)[1]>F(3,4)]
        if bb:cut.append((a,max(bb)))
    for line in bare.splitlines():
        if not line.startswith('(declare-const cb'):continue
        tag=line.split()[1];i,x,j,y=map(int,tag[2:].split('_'));ci,cj=x-1,y-1
        if ci!=-1 and cj!=-1:continue
        a,b=ht(i,ci,j),ht(j,cj,i)
        form=[f'(or (< {h} {his})(> {l} {los}))'for h,l in [(a,b),(b,a)]for his,los in cut]
        out.append(f'(assert (=> {tag} (and '+' '.join(form)+')))')
    return bare+'\n'+'\n'.join(out)
