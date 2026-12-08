"""Bounds on the joint closest pair from the verified rotation-kernel certificates."""
from fractions import Fraction as F
from itertools import combinations
from split_graph import sb
from star import frame

def constraints(shape,word,global_54=False):
    ty=shape.split('-')[0];n=len(ty);gs=[];nf=0
    for t in ty:
        z=1 if t=='3' else 2;gs.append(list(range(nf,nf+z)));nf+=z
    if nf!=9:raise ValueError('Requires nine axes')
    _,os=frame(shape,word)
    # Bounds are expressed in tenths of a degree for k and hundredths for u.
    if global_54:
        scale,foot,parallel,tilt,co=100,5732,5732,3648,F(27,50)
    else:
        scale,foot,parallel,tilt,co=10,578,574,373,F(533,1000)
    h=F(7653,20000)
    assert sb(90-F(foot,scale))[1]<co
    assert sb(90-F(parallel,scale))[1]<F(27,50)
    assert sb(90-F(tilt,scale))[1]<(co+h*h)/(1-h*h)
    cand=[]
    for g in gs:
        if len(g)==1:continue
        a,b=g;gap=f'(* {scale} (- a{a} a{b}))'
        cand.append(f'(or (and (> {gap} (- {parallel}))(< {gap} {parallel}))(< {gap} (- {360*scale-parallel}))(> {gap} {360*scale-parallel}))')
    def sign(i,j,p):
        k,sg=os[i][j];ray=f'z{i}_{k+(n-1)*(sg*(1 if i<j else -1)<0)}'
        f=f'a{p}';return f'(or (and (> {f} {ray})(< {f} (+ 180 {ray})))(< {f} (- {ray} 180)))'
    for e,(i,j) in enumerate(combinations(range(n),2)):
        side=f'(* {scale} side{i}{j})'
        for p in gs[i]:
            for q in gs[j]:
                gap=f'(* {scale} (- h{p}_{e} h{q}_{e}))';same=f'(= {sign(i,j,p)} {sign(j,i,q)})'
                cand.append(f'(and (> {gap} (- {foot})) (< {gap} {foot}) (or (and {same} (< {side} {tilt}))(and (not {same}) (> {side} {180*scale-tilt}))))')
    return '(assert (or '+' '.join(cand)+'))'
