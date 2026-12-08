"""Polynomial form of the eight-line degree-three energy test."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt
from anchor_quaternion import polynomials
from anchor_instances import rational
from octet_kernel import KERNEL, binomial_norm, kernel_value, moment_size


def polynomial():
    blocks=[]
    for l, ms, matrix in KERNEL:
        scale=[F(comb(2*l,l+m),isqrt(binomial_norm(l,m))) for m in ms]
        rows=[[10**6*x*scale[i]*scale[j] for j,x in enumerate(row)] for i,row in enumerate(matrix)]
        blocks.append((l,ms,rows))
    coeffs,denominator,degree=polynomials(blocks)
    return {(2*degree-i-j-k,i,j,k):F(v,denominator[0,0,0])
            for (i,j,k),v in coeffs.items() if v}


def check_polynomial():
    terms=polynomial()
    # Both skew and parallel Euler endpoints are included.
    for q in product((-1,0,1,2),repeat=4):
        if not any(q):continue
        raw=sum(c * q[0]**i * q[1]**j * q[2]**k * q[3]**h for (i,j,k,h),c in terms.items())
        assert raw / sum(v*v for v in q)**3 == kernel_value(q), q
    print(f'{len(terms)} homogeneous monomials checked on 255 relative quaternions.')


def emit(out):
    from centroid_instances import dot,form
    terms=[]
    for exps,c in sorted(polynomial().items()):
        args=[v for v,n in zip('wxyz',exps) for _ in range(n)]
        terms.append(form('*',rational(c),*args))
    out.append('(define-fun octetNumerator ((w Real) (x Real) (y Real) (z Real)) Real '+form('+',*terms)+')')
    qs=[('1','0','0','0')]+[(f'w{i}',f'x{i}',f'y{i}','1') for i in range(1,8)]
    inverses=['1']+[f'invN{i}' for i in range(1,8)]
    values=[]
    for i,j in combinations(range(8),2):
        a,b,c,d=qs[i]
        W=dot((a,b,c,d),qs[j])
        X=dot((form('-',b),a,d,form('-',c)),qs[j])
        Y=dot((form('-',c),form('-',d),a,b),qs[j])
        Z=dot((form('-',d),c,form('-',b),a),qs[j])
        inverse=form('*',inverses[i],inverses[j])
        name=f'F{i}_{j}'
        value=form('*',inverse,inverse,inverse,form('octetNumerator',W,X,Y,Z))
        out.append(f'(define-fun {name} () Real {value})')
        values.append(name)
    out.append(form('assert',form('>=',form('+',rational(7*moment_size()),form('*',2,form('+',*values))),0)))


if __name__=='__main__':
    check_polynomial()
