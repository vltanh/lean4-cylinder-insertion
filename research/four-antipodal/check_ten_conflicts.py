"""Rule out both K4-free graphs with 26 compatible pairs on nine vertices."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'rotation-kernel'))
import verify
from check_edges import polys

EDGES = list(combinations(range(9), 2))


def conflict_pairs(word):
    return {(i,j) for i,j in EDGES if word >> (j*(j-1)//2+i) & 1}


def clique_component_sizes(edges):
    unseen = set(range(9))
    sizes = []
    while unseen:
        component = {min(unseen)}
        while True:
            previous_size = len(component)
            for i,j in edges:
                if i in component or j in component:
                    component.update((i,j))
            if len(component) == previous_size:
                break
        if any(pair not in edges for pair in combinations(sorted(component),2)):
            return []
        unseen -= component
        sizes.append(len(component))
    return sorted(sizes)


def graph_type(edges):
    assert len(edges)==10
    if clique_component_sizes(edges)==[2,3,4]:
        return 'K234'
    assert any(clique_component_sizes(edges-{edge})==[3,3,3] for edge in edges)
    return 'K333 minus one edge'


def polynomial_data(data, recognize=graph_type):
    conflicts=conflict_pairs(data['word'])
    kind=recognize(conflicts)
    Q=[sp.Matrix(entries) for entries in data['Q']]
    assert Q
    for matrix in Q:
        assert matrix.shape==(9,9) and matrix.is_symmetric()
        assert all(matrix[:k,:k].det(method='domain-ge')>0 for k in range(1,10))
    classes={}
    for i,j in EDGES:
        key=((i,j) in conflicts,tuple(matrix[i,j] for matrix in Q))
        classes[key]=1+classes.get(key,0)
    coefficients=data['blocks']
    assert all(0<=r<len(Q) for r,_,_,_ in coefficients)
    kernels=[]
    trace=0
    for r,matrix in enumerate(Q):
        blocks=[[l,indices,values] for k,l,indices,values in coefficients if r==k]
        t,p,q=polys({'blocks':blocks})
        trace+=matrix.trace()*t/100000
        kernels.append((p,q))
    caps=[sp.Rational(value,10**6) for value in data['caps']]
    assert len(caps)==len(classes)
    total=trace+sum(2*count*cap for count,cap in zip(classes.values(),caps))
    print(kind,'upper sum',total,flush=True)
    assert total<0
    support=[]
    for (conflict,weights),cap in zip(classes,caps):
        p=verify.poly(0)
        q=verify.poly(0)
        for weight,(basis_p,basis_q) in zip(weights,kernels):
            p+=(weight/100000)*basis_p
            q+=(weight/100000)*basis_q
        for part in (p,q):
            assert part==verify.poly(part.as_expr().xreplace({verify.X:-verify.X, verify.Y:-verify.Y}))
        support.append((conflict,p,q,cap))
    return kind,support


def compose_xy(p,x,y):
    x_powers=[verify.poly(1)]
    y_powers=[verify.poly(1)]
    for _ in range(p.degree(verify.X)):
        x_powers.append(x_powers[-1]*x)
    for _ in range(p.degree(verify.Y)):
        y_powers.append(y_powers[-1]*y)
    z_powers=[verify.poly(verify.Z)**k for k in range(p.degree(verify.Z)+1)]
    by_xy={}
    for (i,j,k),coefficient in p.terms():
        by_xy[i,j]=by_xy.get((i,j),verify.poly(0))+coefficient*z_powers[k]
    result=verify.poly(0)
    for (i,j),coefficient in by_xy.items():
        result+=x_powers[i]*y_powers[j]*coefficient
    return result


def rectangle(p):
    stack=[(0,verify.bernstein(p,Fraction(1)))]
    count=0
    while stack:
        depth,coefficients=stack.pop()
        count+=1
        if coefficients.min()>0:
            continue
        if depth>=90:
            raise ArithmeticError('strict positivity was not certified')
        left,right=verify.split(coefficients,depth%3)
        stack.extend([(depth+1,left),(depth+1,right)])
    return count


def boxes(conflict,p,q,cap):
    u=(1+verify.X)/2
    v=(1+verify.Y)/2
    t0=sp.Rational(153,400)+sp.Rational(97,400)*u
    if conflict:
        t1=sp.Rational(5,8)+sp.Rational(3,8)*u
        domains=[(sp.Rational(3,8)*verify.Y,t0),((1-t1)*verify.Y,t1)]
    else:
        s=sp.Rational(3,8)+(sp.Rational(5,8)-t0)*v
        domains=[(s,t0),(-s,t0)]
    results=[]
    for s,t in domains:
        x=verify.poly(s-t)
        y=verify.poly(s+t)
        h=verify.poly(cap)-compose_xy(p,x,y)
        qxy=compose_xy(q,x,y)
        j=h**2-(verify.poly(1)-x**2)*(verify.poly(1)-y**2)*qxy**2
        results.append((rectangle(4*h),rectangle(256*j)))
    return results


if __name__=='__main__':
    checked=set()
    for filename in ['ten_conflicts_A.json','ten_conflicts_B.json']:
        data=json.loads(Path(__file__).with_name(filename).read_text())
        name,domains=polynomial_data(data)
        checked.add(name)
        for i,domain in enumerate(domains):
            print('Edge type',i,boxes(*domain),flush=True)
    assert checked=={'K234','K333 minus one edge'}
