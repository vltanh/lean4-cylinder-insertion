"""Bounds on the joint closest pair from the exact 0.533 and parallel-anchor certificates."""
from fractions import Fraction as F
from itertools import combinations
from split_graph import sb
from star import frame

def constraints(shape,word):
    ty=shape.split('-')[0];n=len(ty);gs=[];nf=0
    for t in ty:
        z=1 if t=='3' else 2;gs.append(list(range(nf,nf+z)));nf+=z
    if nf!=9:raise ValueError('Requires nine axes')
    _,os=frame(shape,word);co=F(533,1000);h=F(7653,20000)
    assert sb(F(90)-F(578,10))[1]<co
    assert sb(F(90)-F(574,10))[1]<F(54,100)
    assert sb(F(90)-F(373,10))[1]<(co+h*h)/(1-h*h)
    cand=[]
    for g in gs:
        if len(g)==1:continue
        a,b=g;gap=f'(* 10 (- a{a} a{b}))'
        cand.append(f'(or (and (> {gap} (- 574))(< {gap} 574))(< {gap} (- 3026))(> {gap} 3026))')
    def sign(i,j,p):
        k,sg=os[i][j];ray=f'z{i}_{k+(n-1)*(sg*(1 if i<j else -1)<0)}'
        f=f'a{p}';return f'(or (and (> {f} {ray})(< {f} (+ 180 {ray})))(< {f} (- {ray} 180)))'
    for e,(i,j) in enumerate(combinations(range(n),2)):
        side=f'(* 10 side{i}{j})'
        for p in gs[i]:
            for q in gs[j]:
                gap=f'(* 10 (- h{p}_{e} h{q}_{e}))';same=f'(= {sign(i,j,p)} {sign(j,i,q)})'
                cand.append(f'(and (> {gap} (- 578)) (< {gap} 578) (or (and {same} (< {side} 373))(and (not {same}) (> {side} 1427))))')
    return '(assert (or '+' '.join(cand)+'))'
