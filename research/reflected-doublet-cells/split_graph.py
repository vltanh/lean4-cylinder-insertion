"""A simultaneous split of parallel pairs with both direct and inverse separation."""
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as F
from math import factorial


@lru_cache(None)
def sb(a):
    if a == 90:
        return F(1),F(1)
    low=F(314159*a,18000000)
    high=F(314160*a,18000000)
    def Taylor(x,n):
        return sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(n+1))
    return Taylor(low,5),Taylor(high,6)


def constraints(shape, strength=2, step=10):
    types,tags=shape.split('-')
    groups=[]; ids={}
    for i,t in enumerate(types):
        n=len(ids); vv=range(n,n+(1 if t=='3' else 2));groups.append(list(vv))
        for j in vv:ids[j]=i
    out=[];risk={}
    def add(s):out.append('(assert '+s+')')
    def var(s):out.append('(declare-const '+s+' Bool)');return s
    def OR(xs):return '(or '+' '.join(xs)+')'
    def inequalities(x,l,r):return f'(and (<= {l} {x}) (<= {x} {r}))'
    def sumif(xs):return '(+ '+' '.join('(ite '+x+' 1 0)' for x in xs)+')'
    # For 50..130 degrees, |cos width| <= sin 40 < 0.644. The feasible
    # ellipse for direct/inverse signed distances has an interior point.
    c=F(644,1000);assert sb(40)[1]<c
    for co in [-c,c]:
        assert F(153,200)**2/(2*(1-co))+F(3,4)**2/(2*(1+co))<1
    assert sb(48)[1]<F(3,4) and sb(15)[0]>F(1,4)
    assert sb(13)[1]<F(1,4) and F(2,5)*F(314160,100000)/180 < (F(153,200)-F(3,4))/2
    T=range(0,91,step)
    lower={a:sb(a)[0] for a in T};upper={a:sb(a)[1] for a in T}
    # If A>=a, B<=b, then sin A - sin B >3/4. Such an ordered pair
    # cannot be a conflict measured at 3/4, even in the limiting argument.
    cuts=[]
    for a in T:
        bad=[b for b in T if lower[a]-upper[b]>F(3,4)]
        if bad:cuts.append((a,max(bad)))
    for e,(i,j) in enumerate(combinations(range(len(types)),2)):
        role,reverse=divmod(int(tags[e]),2)
        for a,p in enumerate(groups[i]):
            for b,q in enumerate(groups[j]):
                high,low=(q,p)if reverse^((role==1 and a==1)or(role==2 and b==1))else(p,q)
                h=f'h{high}_{e}'; l=f'(- h{low}_{e})'
                z=var(f'rf{p}_{q}');risk[p,q]=z
                # Limiting conflict has |sin h-sin l| <=3/4, direct >=153/200.
                cond=[f'(>= {h} (/ 2 5))',f'(>= {l} (/ 2 5))',
                      f'(< (- {h} {l}) 77)',f'(< (- {l} {h}) 77)']
                for A,B in [(h,l),(l,h)]:
                    cond.extend(f'(or (< {A} {a})(> {B} {b}))'for a,b in cuts)
                add(f'(=> {z} (and '+' '.join(cond)+'))')
                if strength>=3:
                    # The projections need not have opposite signs outside a
                    # conflict. A compatible edge has a dominating endpoint.
                    opposite=f'(- h{low}_{e})'
                    def win(x,y):
                        return f'(and (>= (+ {x} {y}) 48) (>= (- {x} {y}) 48) (<= {y} 15) (>= {y} (- 15)))'
                    add(f'(=> (not {z}) (or {win(h,opposite)} {win(opposite,h)}))')
    for group in groups:
        if len(group)==1:continue
        p,q=group;x=f'(- a{p} a{q})';minus=f'(- a{q} a{p})'
        moderate=OR([inequalities(u,l,r)for u in(x,minus)for l,r in[(50,130),(230,310)]])
        z=var(f'rf{p}_{q}');risk[p,q]=z
        add(f'(= {z} (not {moderate}))')
    ns=range(len(ids))
    for quad in combinations(ns,4):add(OR(risk[p,q] for p,q in combinations(quad,2)))
    if strength>=2:
        for (p,q),z in risk.items():
            others=[f'(and (not {risk[tuple(sorted((p,j)))]}) (not {risk[tuple(sorted((q,j)))]}))'for j in ns if j!=p and j!=q]
            if len(others)>4:add(f'(=> (not {z})(<= {sumif(others)} 4))')
    if strength>=3 and len(ids)==9:
        add(f'(>= {sumif(risk.values())} 11)')
        add(f'(<= {sumif(risk.values())} 34)')
    if strength>=4 and len(ids)==9:
        cross=[z for (p,q),z in risk.items() if ids[p]!=ids[q]]
        add(f'(<= {sumif(cross)} {len(cross)-2})')
        for k in [1,2,3]:
            for chosen in combinations(ns,k):
                internal=[risk[p,q] for p,q in combinations(chosen,2)]
                neighbors=[OR(risk[tuple(sorted((p,j)))]for p in chosen) for j in ns if j not in chosen]
                enough=f'(>= {sumif(neighbors)} {k})'
                add(OR([*internal,enough]))
    return '\n'.join(out)
