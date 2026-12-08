"""The reflected-conflict graph contains a triangle and three disjoint edges."""
from itertools import combinations


def constraints(shape):
    types=shape.split('-')[0]
    count=sum(1 if t=='3' else 2 for t in types)
    if count!=9:raise ValueError('Nine feet are required')
    def bit(s):return sum(1<<j for j in s)
    def edge(i,j):return f'rf{min(i,j)}_{max(i,j)}'
    def match(vertices):
        if len(vertices)==2:return edge(*vertices)
        return f'factorM{bit(vertices)}'
    out=[]
    for length in (4,6):
        for vertices in combinations(range(9),length):
            terms=[]
            for j in vertices[1:]:
                remain=tuple(i for i in vertices[1:] if i!=j)
                terms.append(f'(and {edge(vertices[0],j)} {match(remain)})')
            out.append(f'(declare-const {match(vertices)} Bool)')
            out.append(f'(assert (= {match(vertices)} (or '+' '.join(terms)+')))') 
    factors=[]
    for triangle in combinations(range(9),3):
        other=tuple(i for i in range(9)if i not in triangle)
        terms=[edge(i,j)for i,j in combinations(triangle,2)]+[match(other)]
        factors.append('(and '+' '.join(terms)+')')
    out.append('(assert (or '+' '.join(factors)+'))')
    return '\n'.join(out)
