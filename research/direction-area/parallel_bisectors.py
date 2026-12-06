"""Hall inequalities for inserting the two bisectors of an existing parallel pair."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import factorial
from star import frame

@cache
def separating_thresholds():
    # Lower and upper Taylor bounds on sin(a°), rounded only by exact rational arithmetic.
    def bounds(a):
        if a<0:
            lo,hi=bounds(-a)
            return -hi,-lo
        if a==90:return F(1),F(1)
        x=F(a*314159,18000000);y=F(a*314160,18000000)
        def series(c,k): return sum((-1)**i*c**(2*i+1)/factorial(2*i+1) for i in range(k+1))
        return series(x,5),series(y,6)
    table={a:bounds(a) for a in range(-90,91)}
    cuts=[]
    for a in range(-45,91,15):
        low,hi=table[a]
        valid=[b for b,(_,u) in table.items() if low-u>F(383,500)]
        if valid:cuts.append((a,max(valid)))
    return cuts

def blockers(shape,word):
    types=shape.split('-')[0]
    groups=[];num=0
    for t in types:
        g=list(range(num,num+(1 if t=='3' else 2)));groups.append(g);num+=len(g)
    if num!=9:raise ValueError('Nine axes required')
    _,orders=frame(shape,word)
    lines=[]
    def number(v):return str(v) if v>=0 else f'(- {-v})'
    def define(k,expr):lines.append(f'(define-fun {k} () Real {expr})');return k
    def cardinality(bs):
        return '(+ '+' '.join(f'(ite {b} 1 0)'for b in bs)+')'
    for i,g in enumerate(groups):
        if len(g)!=2:continue
        a,b=g
        mid=define(f'slotMid{i}',f'(/ (+ a{a} a{b}) 2)')
        diff=define(f'slotDiff{i}',f'(- a{a} a{b})')
        ready=[f'(or (>= {diff} 90) (<= {diff} (- 90)))',f'(and (>= {diff} (- 270)) (<= {diff} 270))']
        contenders=[[],[]]
        for e,(j,k) in enumerate(combinations(range(len(groups)),2)):
            if i not in (j,k):continue
            other=k if i==j else j
            ray,flag=orders[i][other]
            v=define(f'slotOff{i}_{e}',f'(- {mid} z{i}_{ray})')
            h=define(f'slotHeight{i}_{e}',f'(ite (<= {v} 0) (+ 90 {v}) (ite (<= {v} 180) (- 90 {v}) (- {v} 270)))')
            for q in groups[other]:
                for side in (0,1):
                    signed=h if (flag*(1 if i==j else -1)>0) != bool(side) else f'(- {h})'
                    t=f'h{q}_{e}'
                    w=f'slotBlock{i}_{side}_{q}'
                    lines.append(f'(declare-const {w} Bool)')
                    contenders[side].append(w)
                    for a0,b0 in separating_thresholds():
                        aa,bb=number(a0),number(b0)
                        for first,second in ((t,signed),(signed,t)):
                            lines.append(f'(assert (=> {w} (or (< {first} {aa}) (> {second} {bb}))))')
        for cond,bs in zip(ready,contenders):
            lines.append(f'(assert (=> {cond} (>= {cardinality(bs)} 2)))')
        merged=[f'(or {a} {b})' for a,b in zip(*contenders)]
        lines.append(f'(assert (=> (and {ready[0]} {ready[1]}) (>= {cardinality(merged)} 3)))')
    return '\n'.join(lines)
