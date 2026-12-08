"""Pair-moment cancellation on four direction groups."""
from itertools import combinations,product

def constraints(shape,word,coarse=True):
    types,codes=shape.split('-');n=len(types);pairs=list(combinations(range(n),2))
    triple=sorted(combinations(range(n),3),key=lambda t:sum(1<<i for i in t))
    det={t:((word>>k)&1,'mD'+'_'.join(map(str,t)))for k,t in enumerate(triple)}
    first=[];count=0
    for kind in types:first.append(count);count+=1 if kind=='3'else 2
    feet=[range(1 if k=='3'else 2)for k in types];clauses=[];ws={}
    for edge,((i,j),code) in enumerate(zip(pairs,map(int,codes))):
        role,bit=divmod(code,2)
        L=f'mL{i}_{j}'
        for a,b in product(feet[i],feet[j]):
            neg=bit^int(role==1 and a==1 or role==2 and b==1)
            p,q=first[i]+a,first[j]+b
            w=f'crossLog{p}_{q}'
            clauses.extend([f'(declare-const {w} Real)',f'(assert (and (>= {w} (- {L} 16)) (<= {w} (+ {L} 7))))'])
            if coarse:
                x=f'h{p}_{edge}';y=f'h{q}_{edge}'
                if neg:x=f'(- {x})'
                else:y=f'(- {y})'
                # The signed clearance is sin(x)+sin(y). Both below
                # 30 degrees bounds it above by 1, both above give >= 1.
                clauses.append(f'(assert (=> (and (<= {x} 30) (<= {y} 30)) (>= {w} {L})))')
                clauses.append(f'(assert (=> (and (>= {x} 30) (>= {y} 30)) (<= {w} {L})))')
            ws[i,j,a,b]=neg,w
    # Integer upper bounds on 16 log_2(m), exact by m^16 <= 2^B.
    cap={k:(k**16-1).bit_length() for k in range(1,7)}
    for I in combinations(range(n),4):
        coefs=[]
        for h in range(4):
            neg,d=det[I[:h]+I[h+1:]];coefs.append((neg^(h%2),d))
        for endpoints in product(*(feet[i] for i in I)):
            terms=[[],[]]
            for a,b in combinations(range(4),2):
                i,j=I[a],I[b];wsg,w=ws[i,j,endpoints[a],endpoints[b]]
                sign=coefs[a][0]^coefs[b][0]^wsg
                terms[sign].append(f'(+ {coefs[a][1]} {coefs[b][1]} {w})')
            if not all(terms):return '(assert false)'
            for side,other in (terms,terms[::-1]):
                for term in side:
                    if len(other)==1:
                        op='<' if len(side)>1 else '='
                        clauses.append(f'(assert ({op} {other[0]} {term}))')
                    else:
                        bound=cap[len(other)]
                        clauses.append('(assert (or '+' '.join(f'(<= {v} (+ {term} {bound}))'for v in other)+'))')
    return '\n'.join(clauses)
