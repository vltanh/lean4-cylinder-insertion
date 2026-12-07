"""Triangle and longitude constraints on the 36 simultaneous distances among tangency feet."""
from itertools import combinations
from fractions import Fraction as F
from star import frame
from split_graph import sb


def constraints(shape,word,sides=False):
    types,tags=shape.split('-');n=len(types);count=0;groups=[];out=[];D={}
    for typ in types:
        size=1 if typ=='3' else 2;groups.append(list(range(count,count+size)));count+=size
    def side(p,q):return D[tuple(sorted((p,q)))]
    for p,q in combinations(range(count),2):
        z=f'footD{p}_{q}';D[p,q]=z;out.append(f'(declare-const {z} Real)');out.append(f'(assert (and (<= 44 {z})(<= {z} 180)))')
    # Rigid perturbations retain cross-class clearance 7653/10000.
    assert 2*sb(22)[1]<F(7653,10000)
    for g in groups:
        if len(g)==2:
            p,q=g;z=side(p,q);gap=f'(- a{p} a{q})'
            out.append(f'(assert (or (= {z} {gap})(= {z} (- {gap}))(= {z} (- 360 {gap}))(= {z} (+ 360 {gap}))))')
    _,orders=frame(shape,word)
    def positive(i,j,p):
        k,sg=orders[i][j];r=f'z{i}_{k+(n-1)*(sg*(1 if i<j else -1)<0)}'
        return f'(or (and (> a{p} {r})(< a{p} (+ 180 {r})))(< a{p} (- {r} 180)))'
    for e,(i,j) in enumerate(combinations(range(n),2)):
        role,rev=divmod(int(tags[e]),2)
        for k,p in enumerate(groups[i]):
            for l,q in enumerate(groups[j]):
                u,v=(q,p)if rev^((role==1 and k==1)or(role==2 and l==1))else(p,q)
                high,low=f'h{u}_{e}',f'h{v}_{e}';z=side(p,q);gap=f'(- {high} {low})';sm=f'(+ {high} {low})'
                out.append(f'(assert (and (>= {z} {gap}) (<= {z} (- 180 {sm})) (<= {z} (+ 180 {sm}))))')
                if sides:
                    ss=f'side{i}{j}';lo=f'(ite (= {positive(i,j,p)} {positive(j,i,q)}) {ss} (- 180 {ss}))'
                    out.append(f'(assert (and (<= {z} (+ {gap} {lo})) (or (>= {z} (- {lo} {sm}))(>= {z} (+ {lo} {sm})))))')
    for p,q,r in combinations(range(count),3):
        a,b,c=side(p,q),side(p,r),side(q,r)
        out.append(f'(assert (and (<= (+ {a} {b} {c}) 360) (<= {a} (+ {b} {c})) (<= {b} (+ {a} {c})) (<= {c} (+ {a} {b}))))')
    if count==9:out.append('(assert (or '+' '.join(f'(< {s} 59)'for s in D.values())+'))')
    return '\n'.join(out)
