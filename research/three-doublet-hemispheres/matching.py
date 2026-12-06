"""Necessary fractional perfect matching for the antipodal conflict graph."""
from itertools import combinations
def matching(shape):
    types,codes=shape.split('-'); groups=[];n=0
    for t in types:
        group=[n]if t=='3' else[n,n+1];groups.append(group);n+=len(group)
    assert n==9
    cs=[];row=[[] for i in range(n)]
    def add(p,q,eligible):
        w=f'wmEdge{p}_{q}'
        cs.extend([f'(declare-const {w} Real)',f'(assert (>= {w} 0))',f'(assert (=> (> {w} 0) {eligible}))'])
        row[p].append(w);row[q].append(w)
    for group in groups:
        if len(group)==2:
            p,q=group
            delta=f'(- a{p} a{q})'
            add(p,q,f'(or (and (> {delta} 135) (< {delta} 225)) (and (> {delta} (- 225)) (< {delta} (- 135))))')
    for e,(i,j) in enumerate(combinations(range(len(types)),2)):
        code=int(codes[e]);role,sg=divmod(code,2)
        for a,p in enumerate(groups[i]):
            for b,q in enumerate(groups[j]):
                rev=sg^((role==1 and a==1)or(role==2 and b==1))
                pos,neg=(q,p)if rev else(p,q)
                add(p,q,f'(and (> h{pos}_{e} 0) (< h{neg}_{e} 0))')
    cs.extend('(assert (= (+ '+' '.join(r)+') 1))' for r in row)
    return '\n'.join(cs)
