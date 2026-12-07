from fractions import Fraction
from itertools import combinations
from functools import cache

def constraints(shape, word, mode=''):
    from enhanced import WEIGHTS
    from equatorial_caps import equality_knots
    from parallel_bisectors import feet_by_group, number
    from star import frame
    types,tags=shape.split('-')
    groups=feet_by_group(types)
    n=len(groups)
    N=sum(map(len,groups))
    if N not in (5,6,7,8,9):
        raise ValueError('The wide-pair test needs six outside axes')
    edges=list(combinations(range(n),2))
    _,orders=frame(shape,word)
    out=[]
    def define(name,kind,body):
        out.append(f'(define-fun {name} () {kind} {body})')
        return name
    def var(name):
        out.append(f'(declare-const {name} Real)')
        return name
    def neg(x):
        return f'(- {x})'
    def orient(x,s):
        return x if s==1 else neg(x)
    def ass(x):
        out.append(f'(assert {x})')
    margin='(/ 1 1000)'
    for i,grp in enumerate(groups):
        if N-len(grp)<3:continue
        prev={}
        for ix,p in enumerate(grp):
            slacks={}
            for j,other in enumerate(groups):
                if i==j:continue
                e=edges.index(tuple(sorted((i,j))))
                f=1 if i<j else -1
                raw=int(tags[e]);role=raw//2
                outsider=i if role==(1 if i<j else 2) else (j if role else None)
                rank,rev=orders[i][j];sgn=rev*f
                for jx,q in enumerate(other):
                    sign=f*(1-2*(raw&1))*(-1 if (outsider==i and ix or outsider==j and jx) else 1)
                    ray=f'z{i}_{rank+(n-1)*(sgn*sign<0)}'
                    off=f'a{p}'
                    m=var(f'bound{p}x{q}')
                    h=orient(f'h{q}_{e}',sign);z=orient(f'h{p}_{e}',sign)
                    ass(f'(and (>= {m} (- 14))(<= {m} 90)(<= {m} (+ {z} {margin})))')
                    for a,b in equality_knots(-13,3):
                        ass(f'(or (< {m} {number(a)})(> {h} {number(b)}))')
                    if 'J' in mode:
                        from secants import upper
                        for cut in upper(m,h):ass(cut)
                        if ix==0:prev[q]=(m,sign)
                        elif prev[q][1]==sign:ass(f'(= {m} {prev[q][0]})')
                        else:
                            from split_caps import weighted_bounds
                            for k,l,ub in weighted_bounds():
                                ass(f'(>= (+ (* {k} {m})(* {l} {prev[q][0]})) {90*(k+l)-ub})')
                    if 'B' in mode:
                        for k,l,limit in WEIGHTS:
                            ass(f'(>= (- (* {k} {m}) (* {l} {h})) {number(90*(k+l)-limit)})')
                    pos=define(f'cw{p}x{q}','Bool',f'(or (and (> {off} {ray})(< {off} (+ {ray} 180)))(< {off} (- {ray} 180)))')
                    close=f'(- {z} {m})';far=f'(- 180 {z} {m})'
                    lf=define(f'slackL{p}x{q}','Real',f'(ite {pos} {far} {close})')
                    rt=define(f'slackR{p}x{q}','Real',f'(ite {pos} {close} {far})')
                    slacks[q]=(lf,rt)
            outside=min(6,len(slacks))
            left_extra=[];right_extra=[]
            max_width=(8-outside)*45
            if len(grp)==2:
                # The 270-degree safe arc around the antipode of the other foot.
                mate=grp[1-ix]
                diff=define(f'safeDiff{p}','Real',f'(ite (>= a{p} a{mate}) (- a{p} a{mate}) (+ 360 (- a{p} a{mate})))')
                left_extra=[f'(- {diff} 45)']
                right_extra=[f'(- 315 {diff})']
                max_width-=45
            for Q in combinations(slacks,outside):
                name='x'.join(map(str,Q));left=[slacks[q][0]for q in Q]+left_extra;right=[slacks[q][1]for q in Q]+right_extra
                threshold=var(f'leftUpper{p}x{name}')
                ass('(or '+' '.join(f'(< {v} {threshold})'for v in left)+')')
                ass('(or '+' '.join(f'(< (+ {v} {threshold}) (/ {max_width*1000+1} 1000))'for v in right)+')')
    return '\n'.join(out)
