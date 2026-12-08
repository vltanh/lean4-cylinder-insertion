"""Bernstein replay for the normalized cap on the 21 outsider pairs."""
from fractions import Fraction
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_foot_kernel as verifier


def scaled(array, denominator):
    values = [x*denominator for x in array]
    if any(x.denominator != 1 for x in values):
        raise ArithmeticError('Univariate Bernstein denominator mismatch')
    return np.array([int(x) for x in values], dtype=object)


def check(blocks, cutoff, cap, native, angular_partition=False):
    order = max(l for l, _, _ in blocks)
    angular_scale = lcm(*(comb(2*order,i) for i in range(2*order+1)))
    tilt_scale = lcm(*(comb(order,i) for i in range(order+1)))
    fourier_scale = lcm(*(comb(2*l,l+m) for l, modes, _ in blocks for m in modes))

    @lru_cache(None)
    def angular(m, sine):
        return scaled(verifier.halfangle(order,m,sine),angular_scale)

    @lru_cache(None)
    def tilt(l, m, n, sine):
        return scaled(verifier.tilt(order,l,m,n,sine),tilt_scale)

    trace = 0
    for l, modes, raw in blocks:
        matrix = sp.Matrix(raw)
        if (type(l) is not int or l < 1 or not modes or len(set(modes)) != len(modes)
            or any(type(m) is not int or not l%2 <= m <= l or m%2 != modes[0]%2 for m in modes)
            or matrix.shape != (len(modes),len(modes)) or not matrix.is_symmetric()
            or any(type(v) is not int for row in raw for v in row)
            or any(matrix[:j,:j].det() <= 0 for j in range(1,len(modes)+1))):
            raise ValueError('Invalid positive Fourier block')
        for i, m in enumerate(modes):
            trace += (fourier_scale//comb(2*l,l+m))*(2 if m else 1)*raw[i][i]
    base = verifier.tensor(angular(0,False), angular(0,False),
                           np.full(order+1,tilt_scale,dtype=object))
    one = np.array([Fraction(1),Fraction(1)], dtype=object)
    vertical = np.array([Fraction(-1),Fraction(1)], dtype=object)
    d = verifier.halfangle(1,0,False)
    c, s = verifier.halfangle(1,1,False), verifier.halfangle(1,1,True)
    results = []
    for cosine in (-1,1):
        first = None
        for orientation in (-1,1):
            polynomial = np.zeros(base.shape, dtype=object)
            for l, modes, raw in blocks:
                for i, m in enumerate(modes):
                    scale = fourier_scale//comb(2*l,l+m)
                    for j, n in enumerate(modes):
                        weight = scale*raw[i][j]
                        if weight:
                            polynomial += weight*cosine**m*verifier.tensor(
                                angular(m,False),angular(n,False),tilt(l,m,n,l%2))
                            if m*n:
                                polynomial -= weight*cosine**(m+1)*orientation*verifier.tensor(
                                    angular(m,True),angular(n,True),tilt(l,m,n,1-l%2))
            numerator = trace*cap.numerator*base - cap.denominator*polynomial
            denominator = cap.denominator*10**6*fourier_scale*angular_scale**2*tilt_scale
            clearance = (Fraction(7653,10000)*verifier.tensor(d,d,one)
                         + cosine*verifier.tensor(c,d,one) - verifier.tensor(d,c,one))
            foot = (cosine*verifier.tensor(c,c,one) - orientation*verifier.tensor(s,s,vertical)
                    - cutoff*verifier.tensor(d,d,one))
            # Compare exact fields before any chart-specific rescaling.
            fields = [numerator,verifier.lower(clearance),verifier.lower(foot)]
            if first is None:
                if angular_partition:
                    results.extend(partitioned_cover(fields, denominator, cosine, native))
                else:
                    ticks = (numerator*verifier.PRECISION)//denominator
                    if any(abs(x) >= 2**60 for x in ticks.flat):
                        raise OverflowError('Native pair-bound range exceeded')
                    results.append(verifier.native_cover(
                        [np.array(ticks,dtype=np.int64), *fields[1:]],native,True,False))
                first = fields
            elif not all(np.array_equal(a[:,:,::-1],b) for a,b in zip(first,fields)):
                raise ValueError('Reflected sine signs differ')
    print('Outsider-pair Bernstein boxes:', *(n for n,_ in results), flush=True)


def half(field, axis, side):
    """Exact restriction multiplied by 2^degree, using de Casteljau weights."""
    n = field.shape[axis]-1
    if side == 0:
        weights = [[comb(k,i)*2**(n-k) if i<=k else 0 for i in range(n+1)]
                   for k in range(n+1)]
    else:
        weights = [[comb(n-k,i-k)*2**k if i>=k else 0 for i in range(n+1)]
                   for k in range(n+1)]
    return np.moveaxis(np.tensordot(np.array(weights,dtype=object),field,axes=(1,axis)),0,axis)


def partitioned_cover(fields, denominator, cosine, native):
    # Negative cosine admits an x-y exchange. Checking the first lower
    # half and the upper-upper quadrant then covers the entire square.
    if cosine == -1 and not all(np.array_equal(a,a.swapaxes(0,1)) for a in fields):
        raise ValueError('Cannot exchange the two angular coordinates')
    results = []
    for path in (([0], [1,1]) if cosine == -1 else ([],)):
        target, clearance, foot = fields
        constraints = [clearance.astype(object),foot.astype(object)]
        den = denominator
        for axis, side in enumerate(path):
            den *= 2**(target.shape[axis]-1)
            target = half(target,axis,side)
            constraints = [half(a,axis,side)//2**(a.shape[axis]-1) for a in constraints]
        maximum = max(abs(x) for x in target.flat)
        if maximum == 0:
            raise ValueError('Zero pair-cap polynomial')
        scale = 1
        while maximum*(2*scale) < 2**59*den:
            scale *= 2
        ticks = target*scale//den
        if any(abs(x) >= 2**60 for x in ticks.flat):
            raise OverflowError('Partitioned coefficient range exceeded')
        data = [np.array(a,dtype=np.int64) for a in [ticks,*constraints]]
        results.append(verifier.native_cover(data,native,True,False))
    return results
