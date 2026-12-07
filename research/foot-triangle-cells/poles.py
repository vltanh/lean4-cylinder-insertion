"""Bounds on the number of feet near either orientation of a group direction."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from star import frame
from split_graph import sb
from parallel_bisectors import feet_by_group

@cache
def thresholds():
    result=[]
    for latitude in (12,22,30,36,39):
        admissible=[g for g in range(45,90) if sb(g)[0]*sb(90-latitude)[0]>=Fraction(19,25)]
        if admissible:result.append((latitude,min(admissible)))
    return result


def constraints(shape, word):
    types=shape.split('-')[0];groups=feet_by_group(types);n=len(types)
    _,orders=frame(shape,word)
    ed={p:k for k,p in enumerate(combinations(range(n),2))}
    clauses=[]
    for i in range(n):
        towards=[[],[]]
        for j in range(n):
            if j==i:continue
            a,b=sorted((i,j));side=f'side{a}{b}';e=ed[a,b]
            r,sign=orders[j][i]
            ray=f'z{j}_{r+(n-1)*(sign*(1 if j<i else -1)<0)}'
            for p in groups[j]:
                foot=f'a{p}';lat=f'h{p}_{e}'
                pos=f'(or (and (> {foot} {ray}) (< {foot} (+ 180 {ray}))) (< {foot} (- {ray} 180)))'
                if j<i:pos=f'(not {pos})'
                assoc=f'poleSign{i}_{p}';cap=f'poleCap{i}_{p}'
                clauses.append(f'(define-fun {assoc} () Bool {pos})')
                bounds=[f'(and (>= {lat} (- {h})) (<= {lat} {h}) (>= {side} {g}) (<= {side} {180-g}))'
                        for h,g in thresholds()]
                clauses.append(f'(define-fun {cap} () Bool (or '+' '.join(bounds)+'))')
                towards[0].append(f'(and {assoc} {cap})')
                towards[1].append(f'(and (not {assoc}) {cap})')
        for similar in towards:clauses.append('(assert ((_ at-most 2) '+' '.join(similar)+'))')
    return '\n'.join(clauses)
