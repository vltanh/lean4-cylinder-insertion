from itertools import permutations
from collections import Counter
from orders import E,F,O,VERTEX_ACTIONS,strict_extremum_at_some_endpoint,canonical_order

def orbit(x,cut):
    hi=max(x)
    return min((tuple((hi-x[e]) if rev else x[e] for e in action),
                hi+1-cut if rev else cut) for action in VERTEX_ACTIONS for rev in (0,1))

def disjoint_extremes(x):
    return all(not set(E[i]).intersection(E[j]) for i in range(6) if x[i]==min(x)
               for j in range(6) if x[j]==max(x))

reps=set()
for order in permutations(range(6)):
    rank={edge:i for i,edge in enumerate(order)}
    if all(strict_extremum_at_some_endpoint(rank,e) for e in range(6)) and not set(E[order[0]]).intersection(E[order[5]]):
        reps.add(canonical_order(order))
assert reps=={(0,1,4,2,3,5)}
before=set();after=set()
for order in sorted(O):
    for mask in range(32):
        levels=[0]
        for j in range(5):levels.append(levels[-1]+((mask>>j)&1))
        x=dict(zip(order,levels))
        if not all(strict_extremum_at_some_endpoint(x,e) for e in range(6)):continue
        x=tuple(x[e] for e in range(6))
        for cut in range(1,max(x)+1):
            if not 2<=sum(v<cut for v in x)<=4: continue
            rep=orbit(x,cut);before.add(rep)
            if disjoint_extremes(x):after.add(rep)
print('Strict-order permutations surviving modulo relabeling and reversal:',reps)
for n in [4,5,6]:
    aa=[v for v in before if max(v[0])+1==n];bb=[v for v in after if max(v[0])+1==n]
    print(n,'levels, signed orbits before and after:',len(aa),len(bb),sorted(bb))
assert len([v for v in after if max(v[0])+1==4])==1
