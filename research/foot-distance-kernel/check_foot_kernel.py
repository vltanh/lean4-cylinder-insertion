"""Certify a two-point rotation bound with a cutoff on the foot dot product."""
import argparse
from functools import cache
from fractions import Fraction as Fr
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable Python assertions")
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "rotation-kernel"))
try:
    import verify as rotation
except ImportError:
    raise SystemExit("The sibling rotation-kernel/verify.py is required.")

T = sp.symbols("t", real=True)
PRECISION = 2**30


def bern(coeff, degree):
    """Bernstein coefficients on [0,1] of a univariate power expansion."""
    return np.array([sum(Fr(coeff[j]) * Fr(comb(k,j),comb(degree,j))
                         for j in range(min(k+1,len(coeff))))
                     for k in range(degree+1)], dtype=object)


@cache
def halfangle(order, m, sine):
    # sin(theta) = 2t/(1+t^2), cos(theta) = (1-t^2)/(1+t^2).
    raw = (1+sp.I*T)**(2*m)
    raw = (sp.im(raw) if sine else sp.re(raw)).expand()*(1+T*T)**(order-m)
    polynomial=sp.Poly(raw,T)
    return bern([polynomial.nth(i) for i in range(2*order+1)], 2*order)


@cache
def tilt(order,l,m,n,sine):
    # core(l,i,j) is a sum of t^(l-e) (1-t)^e. Degree elevation
    # multiplies this by (t + (1-t))^(order-l) before normalization.
    weights = [0] * (l+1)
    for i, si in rotation.signs(m, sine):
        for j, sj in rotation.signs(n, sine):
            a, b = l+i, l+j
            for h in range(max(0, a-b), min(a, 2*l-b)+1):
                twice = b-a+2*h
                assert twice % 2 == 0
                weights[l-twice//2] += si*sj*(-1)**h*comb(2*l-b,h)*comb(b,a-h)
    return np.array([
        Fr(sum(weights[r]*comb(order-l,k-r) for r in range(max(0,k-order+l),min(k,l)+1)),
           comb(order,k))
        for k in range(order+1)], dtype=object)


def tensor(x,y,z):
    return x[:,None,None]*y[None,:,None]*z[None,None,:]


def lower(A, precision=PRECISION):
    ints=[int((x*precision)//1) for x in A.flat]
    if max(map(abs,ints))>=2**60:
        raise OverflowError("Bernstein coefficients exceed replay precision")
    return np.array(ints,dtype=np.int64).reshape(A.shape)


def generate(data, cutoff, count, s1, orient, near):
    blocks=data["blocks"]
    order=max(l for l,_,_ in blocks)
    denominator=halfangle(order,0,False)
    one=np.full(order+1,Fr(1),dtype=object)
    den=tensor(denominator,denominator,one)
    total=Fr(0)
    pol=np.full(den.shape,Fr(0),dtype=object)
    for l,ms,rows in blocks:
        H=sp.Matrix(rows)
        assert ms and len(set(ms))==len(ms) and all(m%2==ms[0]%2 and l%2<=m<=l for m in ms)
        assert H.shape==(len(ms),len(ms)) and H.is_symmetric()
        assert all(H[:j,:j].det()>0 for j in range(1,len(ms)+1))
        for i,m in enumerate(ms):
            unit=Fr(1,10**6*comb(2*l,l+m))
            total+=unit*int(H[i,i])*(2 if m else 1)
            for j,n in enumerate(ms):
                scale=unit*int(H[i,j])
                if scale:
                    pol+=scale*s1**m*tensor(halfangle(order,m,False),
                        halfangle(order,n,False),tilt(order,l,m,n,l%2))
                    if m*n:
                        pol-=scale*s1**(m+1)*orient*tensor(halfangle(order,m,True),
                            halfangle(order,n,True),tilt(order,l,m,n,1-l%2))
    # If k<=count pairs are near, sum F over off-diagonal ordered pairs is bounded
    # by 72*cap_far+2*count*penalty. The following cap also allows equality k=count.
    pen=Fr(str(data.get("penalty",0)))
    assert pen>=0
    cap=-total/8-Fr(count,36)*pen+(pen if near else 0)
    if "parallel_minimum" in data:
        assert not near and count==0
        minimum = Fr(data["parallel_minimum"])
        assert Fr(1,2) <= minimum < cutoff
        # The two closest parallel axes give a pure z-rotation. Only diagonal
        # weights contribute, with factors cos(m theta) = T_m(cos theta).
        term = sum(Fr(H[i][i]*(2 if m else 1),10**6*comb(2*l,l+m))*sp.chebyshevt(m,T)
                   for l,ms,H in blocks for i,m in enumerate(ms))
        expression = sp.Poly(term.subs(T,minimum+(cutoff-minimum)*T),T)
        maximum = max(bern([expression.nth(i) for i in range(order+1)],order))
        cap = -(9*total+2*maximum)/70
    if "anchor_bound" in data:
        assert not near and count==0
        cap=-(9*total+2*Fr(data["anchor_bound"]))/70
    precision_bits = data.get('kernel_precision_bits', 30)
    if type(precision_bits) is not int or not 1 <= precision_bits <= 30:
        raise ValueError('Expected 1 through 30 bits of kernel coefficient precision')
    target=lower(cap*den-pol, 1 << precision_bits)
    d=halfangle(1,0,False)
    c=halfangle(1,1,False);s=halfangle(1,1,True)
    iz=np.array([Fr(1),Fr(1)],dtype=object)
    z=np.array([Fr(-1),Fr(1)],dtype=object)
    base=tensor(d,d,iz)
    clearance=Fr(data.get("clearance","7653/10000"))*base+s1*tensor(c,d,iz)-tensor(d,c,iz)
    foot=s1*tensor(c,c,iz)-orient*tensor(s,s,z)-cutoff*base
    return [target,lower(clearance),lower(-foot if near else foot)]


def cover(fields):
    stack=[(0,fields)];visited=0;deepest=0
    while stack:
        depth,arr=stack.pop();visited+=1;deepest=max(deepest,depth)
        if any(a.min()>0 for a in arr):continue
        if depth>=90:raise ValueError("A parameter box survived the depth limit")
        split=[rotation.split(a,depth%3) for a in arr]
        stack.extend((depth+1,[pair[k] for pair in split]) for k in range(2))
    return visited,deepest


def elevate_lower(array, shape):
    """Elevate integral lower bounds to a common tensor Bernstein degree."""
    result = array.astype(object)
    for axis, size in enumerate(shape):
        degree = result.shape[axis] - 1
        target = size - 1
        assert degree <= target
        weights = np.array([
            [Fr(comb(degree, i)*comb(target-degree, k-i), comb(target, k))
             if 0 <= k-i <= target-degree else Fr(0) for i in range(degree+1)]
            for k in range(target+1)], dtype=object)
        result = np.moveaxis(np.tensordot(weights, result, axes=(1, axis)), 0, axis)
    return np.array([int(x//1) for x in result.flat], dtype=np.int64).reshape(shape)


def native_cover(fields, binary, combine=False, unrestricted=False):
    import ctypes
    cpu=ctypes.CDLL(str(binary))
    f=cpu.verify_cone if combine else cpu.verify_cover
    i64=ctypes.c_int64
    ii=ctypes.c_int
    pi64=ctypes.POINTER(i64); pii=ctypes.POINTER(ii)
    f.argtypes=[pi64,pii,pi64,pii]; f.restype=ii
    if combine:
        conditions = fields[1:2] if unrestricted else fields[1:]
        fields = [fields[0], *(elevate_lower(a, fields[0].shape) for a in conditions)]
        f.argtypes = [pi64,pii,pi64,pii,ii]
    coeff=np.concatenate([a.ravel() for a in fields]).astype(np.int64)
    dims=np.array([x for a in fields for x in a.shape],dtype=np.intc)
    count=i64();depth=ii()
    extra = [len(fields)] if combine else []
    status=f(coeff.ctypes.data_as(pi64),dims.ctypes.data_as(pii),
             ctypes.byref(count),ctypes.byref(depth),*extra)
    if status!=1:raise ValueError(f'Uncertified box or invalid input after {count.value} nodes')
    return count.value,depth.value


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("certificate",type=Path);p.add_argument("cutoff",type=Fr)
    p.add_argument("count",type=int,default=0,nargs="?")
    p.add_argument("--native",type=Path,help="compiled bernstein_cover shared object")
    p.add_argument("--symmetry",action="store_true",help="check the second sine sign by exact reflection of the first")
    p.add_argument("--combine", action="store_true", help="prove local Bernstein bounds using nonnegative clearance multipliers")
    args=p.parse_args()
    assert 0<=args.count<=36 and -1<args.cutoff<=1
    data=json.loads(args.certificate.read_text())
    clearance = Fr(data.get("clearance","7653/10000"))
    if not 0 < clearance <= 2:
        p.error("Clearance must be positive and at most two")
    upper_bound = args.cutoff == 1
    if args.combine and not args.native:
        p.error("--combine requires the native backend")
    if upper_bound and (args.count or any(k in data for k in ("anchor_bound","parallel_minimum"))):
        p.error("An unrestricted upper bound needs an ordinary nine-axis kernel")
    if not upper_bound and clearance != Fr(7653,10000):
        p.error("The closest-pair certificates use clearance 7653/10000")
    if "cutoff" in data and Fr(data["cutoff"]) != args.cutoff:
        raise ValueError("Cutoff disagrees with the certificate")
    if "anchor_bound" in data:
        if "parallel_minimum" in data or args.count:
            raise ValueError("Conflicting certificate domains")
        from anchor_quaternion import checkroot
        print("Distinguished-pair boxes verified:",checkroot(data,args.cutoff),flush=True)
    if data.get('angular_partition') is True:
        if args.count or not args.native or 'anchor_bound' in data or 'parallel_minimum' in data or upper_bound:
            p.error("A partitioned closest-foot replay needs the native verifier and an ordinary pair cap")
        sys.path.insert(0,str(Path(__file__).resolve().parent/'anchored-moment'))
        from pair_bound import check
        check(data['blocks'], args.cutoff, Fr(-1,8), args.native.resolve(), angular_partition=True)
        print("Every nine-axis packing at clearance 7653/10000 has a foot dot product strictly above",args.cutoff)
        return
    for near in ([False,True] if args.count else [False]):
        for s1 in [-1,1]:
            first_fields=None
            for orient in [-1,1]:
                fields=generate(data,args.cutoff,args.count,s1,orient,near)
                if args.symmetry and first_fields is not None:
                    if not all(np.array_equal(left[:,:,::-1],right) for left,right in zip(first_fields,fields)):
                        raise ValueError("The two sign domains did not agree under tilt reflection")
                    print("Verified reflected sine-sign domain for first cosine sign",s1,flush=True)
                    continue
                first_fields=fields
                result=native_cover(fields,args.native.resolve(),args.combine,upper_bound) if args.native else cover(fields)
                print("near",near,"first cosine sign",s1,"sine product sign",orient,
                      "boxes",result[0],"depth",result[1],flush=True)
    if upper_bound:
        print("No nine-axis packing has clearance at least",clearance,flush=True)
    elif "anchor_bound" in data:
        print("Excluded original closest-foot cube",data["cube"],"at the exact octagonal clearance.",flush=True)
    elif "parallel_minimum" in data:
        print("Excluded a closest-foot parallel pair throughout",
              data["parallel_minimum"],"to",args.cutoff,flush=True)
    else:
        print("Every nine-axis packing at clearance 7653/10000 has at least",
              args.count+1,"foot dot products strictly above",args.cutoff,flush=True)


if __name__=="__main__":
    main()
