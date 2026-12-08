"""Exact polynomial minorants for a rational combination of rotated kernels."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from anchor_quaternion import gaussian, mulnorm
from check_foot_kernel import rotation
from check_frame_moments import complex_powers

PRECISION = 2**66


def gaussian_product(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def spin_numerator(quaternion, degree):
    """Unnormalized symmetric-power matrix, split into Gaussian integer parts."""
    w, x, y, z = quaternion
    n = 2*degree
    a, b, c, d = [complex_powers(u, v, n) for u, v in
                  [(w,z), (-y,-x), (y,-x), (w,-z)]]
    real = np.empty((n+1, n+1), dtype=object)
    imag = np.empty_like(real)
    for k in range(n+1):
        first = [gaussian_product(a[n-k-j], b[j]) for j in range(n-k+1)]
        second = [gaussian_product(c[k-j], d[j]) for j in range(k+1)]
        fr, fi = [np.array([u[i]*comb(n-k,j) for j,u in enumerate(first)], dtype=object)
                  for i in (0,1)]
        sr, si = [np.array([u[i]*comb(k,j) for j,u in enumerate(second)], dtype=object)
                  for i in (0,1)]
        real[:,k] = np.convolve(fr,sr) - np.convolve(fi,si)
        imag[:,k] = np.convolve(fr,si) + np.convolve(fi,sr)
    return real, imag


def translated_matrices(blocks, atoms, weights):
    order = max(l for l, _, _ in blocks)
    common = lcm(*(comb(2*l,l+m) for l, modes, _ in blocks for m in modes))
    original = [np.zeros((2*l+1,2*l+1), dtype=object) for l in range(order+1)]
    for l, modes, matrix in blocks:
        for i, m in enumerate(modes):
            for j, n in enumerate(modes):
                coefficient = matrix[i][j]*(common//comb(2*l,l+m))
                for s, left in rotation.signs(m, l%2):
                    for t, right in rotation.signs(n, l%2):
                        original[l][l+s,l+t] += coefficient*left*right

    trace = sum(matrix.trace() for matrix in original)
    if trace <= 0:
        raise ValueError('Positive diagonal trace required')
    translated = []
    for l, matrix in enumerate(original):
        real, imag = np.zeros_like(matrix), np.zeros_like(matrix)
        if matrix.any():
            for (w,x,y,z), weight in zip(atoms, weights):
                divisor = trace * (w*w+x*x+y*y+z*z)**l
                sr, si = spin_numerator((w,-x,-y,-z), l)
                real += weight*((PRECISION*(sr.T @ matrix))//divisor)
                imag += weight*((PRECISION*(si.T @ matrix))//divisor)
        translated.append((real, imag))
    return translated


@lru_cache(None)
def signed_binomials(a, b):
    """Coefficients of (1+t)^a(1-t)^b."""
    return tuple(sum(comb(a,j)*comb(b,n-j)*(-1)**(n-j)
                     for j in range(max(0,n-b), min(a,n)+1))
                 for n in range(a+b+1))


def potential_polynomial(matrices):
    """Compute the homogeneous numerator in the chart w=1."""
    polynomial = {}
    for l, (real, imag) in enumerate(matrices):
        if l:
            polynomial = mulnorm(polynomial)
        layer = defaultdict(int)
        for h in range(2*l+1):
            for k in range(2*l+1):
                r, s = real[h,k], imag[h,k]
                if not r and not s:
                    continue
                for j in range(max(0,h-k), min(h,2*l-k)+1):
                    a, d = 2*l-k-j, h-j
                    c = k-d
                    factor = (-1)**j*comb(2*l-k,j)*comb(k,d)
                    for v, cross in enumerate(signed_binomials(j,c)):
                        if cross:
                            for e, height in enumerate(signed_binomials(a,d)):
                                if height:
                                    u, t = gaussian(v+e)
                                    layer[v,j+c-v,e] += factor*cross*height*(r*u-s*t)
        for term, coefficient in layer.items():
            polynomial[term] = polynomial.get(term, 0) + coefficient
    return polynomial


def evaluate(q, polynomial, order, denominator):
    powers = [[a**j for j in range(2*order+1)] for a in q]
    w, x, y, z = powers
    numerator = sum(c*w[2*order-i-j-k]*x[i]*y[j]*z[k]
                    for (i,j,k),c in polynomial.items())
    return Fraction(numerator, denominator*sum(v*v for v in q)**order)


def potential(blocks, record):
    atoms, weights = record['atoms'], record['weights']
    if len(atoms) != len(weights) or not atoms:
        raise ValueError('Provide one positive integer weight per atom')
    if any(len(q) != 4 or any(type(x) is not int for x in q) or not any(q) for q in atoms):
        raise ValueError('Expected nonzero integer quaternions')
    if any(type(w) is not int or w <= 0 for w in weights):
        raise ValueError('Expected positive integer weights')
    matrices = translated_matrices(blocks, atoms, weights)
    order = len(matrices)-1
    polynomial = potential_polynomial(matrices)
    denominator = sum(weights)*PRECISION
    error = Fraction(sum(2*(2*l+1)**2 * 2**l for l in range(1,order+1)), PRECISION)
    norm_upper = sum(Fraction(w,sum(weights))*evaluate(q,polynomial,order,denominator)
                     for q,w in zip(atoms,weights)) + error
    return polynomial, order, denominator, error, norm_upper


def bernstein_charts(polynomial, order, denominator, threshold):
    """Round the two exact tensor Bernstein fields downward on [-1,1]^3."""
    n = 2*order
    diff = {k:v*threshold.denominator for k,v in polynomial.items()}
    for x in range(order+1):
        for y in range(order-x+1):
            for z in range(order-x-y+1):
                key = (2*x,2*y,2*z)
                coefficient = comb(order,x)*comb(order-x,y)*comb(order-x-y,z)
                diff[key] = diff.get(key,0) - threshold.numerator*denominator*coefficient

    common = lcm(*(comb(n,h) for h in range(n+1)))
    basis = np.array([[sum(comb(j,h)*(-1)**(j-h)*2**h*comb(i,h)*(common//comb(n,h))
                           for h in range(min(i,j)+1)) for j in range(n+1)]
                      for i in range(n+1)], dtype=object)
    for chart in (0,3):
        field = np.zeros((n+1,n+1,n+1), dtype=object)
        for (i,j,k), coefficient in diff.items():
            exponents = [n-i-j-k,i,j,k]
            del exponents[chart]
            field[tuple(exponents)] += coefficient
        for axis in range(3):
            field = np.moveaxis(np.tensordot(basis,field,axes=(1,axis)),0,axis)
        field = (field*2**30)//(common**3*denominator*threshold.denominator)
        if any(abs(x) >= 2**59 for x in field.flat):
            raise OverflowError('Native Bernstein range exceeded')
        yield chart, np.array(field, dtype=np.int64)
