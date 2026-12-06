"""Spherical distances are cut-measure marginals of the planes perpendicular to all directions."""
from itertools import combinations
from functools import lru_cache


@lru_cache(None)
def constraints(n, word):
    triples = sorted(sum(1 << i for i in t) for t in combinations(range(n),3))
    circuits = []
    for q in combinations(range(n),4):
        qmask = sum(1 << i for i in q)
        signs = sum(((j ^ (word >> triples.index(qmask^(1<<i)))) & 1) << i for j,i in enumerate(q))
        circuits.append((qmask,signs))
    patterns = [v for v in range(0,1 << n,2) if all((v&q)!=s and ((v^q)&q)!=s for q,s in circuits)]
    if len(patterns)!=1+n*(n-1)//2:
        raise ValueError((n,word))
    lines = []
    for v in patterns:
        lines.extend([f'(declare-const sideCell{v} Real)', f'(assert (> sideCell{v} 0))'])
    lines.append('(assert (= (+ '+' '.join(f'sideCell{v}' for v in patterns)+') 180))')
    for i,j in combinations(range(n),2):
        crossing = [v for v in patterns if ((v>>i)^(v>>j))&1]
        lines.append(f'(assert (= side{i}{j} (+ '+' '.join(f'sideCell{v}' for v in crossing)+')))')
    return '\n'.join(lines)
