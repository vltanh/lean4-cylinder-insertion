"""Replacement by a regular 45-degree arc of parallel tangent lines."""
from itertools import combinations
from parallel_bisectors import separating_thresholds
from star import frame

def constraints(shape,word,offsets=(1,-1,2,-2),pairs=((1,2),(-1,-2),(-1,1))):
    types,codes=shape.split('-')
    _,orders=frame(shape,word)
    edges=list(combinations(range(len(types)),2))
    groups=[];cnt=0
    for t in types:
        n=1 if t=='3' else 2
        groups.append(list(range(cnt,cnt+n)))
        cnt+=n
    lines=[]
    def num(a):return f'(- {-a})'if a<0 else str(a)
    def define(k,src):
        lines.append(f'(define-fun {k} () Real {src})')
        return k
    for i,group in enumerate(groups):
        count=cnt-len(group)
        if count<6:continue
        for pos,p in enumerate(group):
            flags={}
            for e,(u,v) in enumerate(edges):
                if i not in (u,v):continue
                j=u if i==v else v
                index,sg=orders[i][j];sg*=1 if i<j else -1
                for step in offsets:
                    t=45*step
                    if t<0:t+=360
                    raw=define(f'rR{p}_{e}_{t}',f'(+ (- a{p} z{i}_{index}) {t})')
                    off=define(f'rO{p}_{e}_{t}',f'(ite (> {raw} 360) (- {raw} 360) {raw})')
                    h=define(f'rH{p}_{e}_{t}',f'(ite (<= {off} 0) (+ 90 {off}) (ite (<= {off} 180) (- 90 {off}) (- {off} 270)))')
                    if sg<0:h=f'(- {h})'
                    for jj,q in enumerate(groups[j]):
                        role,rev=divmod(int(codes[e]),2)
                        left,right=(pos,jj)if i<j else(jj,pos)
                        neg=rev^(role==1 and left==1)^(role==2 and right==1)^(i>j)
                        height=f'h{q}_{e}';old=f'h{p}_{e}'
                        eligible=f'rB{p}_{q}_{t}'
                        flags[step,q]=eligible
                        lines.append(f'(declare-const {eligible} Bool)')
                        comp='>=' if neg else '<='
                        lines.append(f'(assert (=> {eligible} ({comp} {h} {old})))')
                        for a,b in separating_thresholds():
                            for x,y in ((h,height),(height,h)):
                                lines.append(f'(assert (=> {eligible} (or (< {x} {num(a)}) (> {y} {num(b)}))))')
            for k,l in pairs:
                cs=[f'(ite (or {flags[k,q]} {flags[l,q]}) 1 0)'for others in groups if others!=group for q in others]
                # Six compatible outsiders together with the trial triple would suffice.
                lines.append('(assert (>= (+ '+' '.join(cs)+f') {count-5}))')
    return '\n'.join(lines)
