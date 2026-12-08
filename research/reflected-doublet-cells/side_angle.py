"""Joint angular-distance inequalities for a spherical triangle and its polar."""
from itertools import combinations
from star import frame


def constraints(shape, word):
    n=len(shape.split('-')[0]); _, orders=frame(shape,word)
    out=[]
    for tri in combinations(range(n),3):
        angles=[];sides=[]
        for vertex in tri:
            i,j=[x for x in tri if x!=vertex]
            a,pa=orders[vertex][i];b,pb=orders[vertex][j]
            low,high=sorted((a,b))
            gap=f'(- z{vertex}_{high} z{vertex}_{low})'
            angles.append(gap if pa==pb else f'(- 180 {gap})')
            sides.append(f'side{i}{j}')
        for opposite in range(3):
            for dual in [False,True]:
                # The polar triangle has sides pi-A, pi-B, pi-C and angles pi-a, pi-b, pi-c.
                av=angles if not dual else [f'(- 180 {side})'for side in sides]
                sv=sides if not dual else [f'(- 180 {ang})'for ang in angles]
                a,b=[av[i]for i in range(3)if i!=opposite];c=av[opposite];v=sv[opposite]
                d=f'(- {c} {v})';p=f'(- 180 (+ {a} {b}))'
                out.append(f'(assert (or (<= {d} {p}) (<= {d} (- {p}))))')
                d=f'(- {v} {c})';p=f'(- {a} {b})'
                out.append(f'(assert (or (<= {d} {p}) (<= {d} (- {p}))))')
    return '\n'.join(out)
