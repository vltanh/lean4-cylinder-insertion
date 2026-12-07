"""Check rotational moment blocks of an edge distribution on compatible frames."""
import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, isqrt
from pathlib import Path


SCALE = 10**10
GAP = Fraction(766, 1000)
MARGIN = Fraction(1, 10**7)


def relative(p, q):
    """Hamilton product conjugate(p) * q in homogeneous [w,x,y,z] coordinates."""
    a, b, c, d = p
    w, x, y, z = q
    return (a*w+b*x+c*y+d*z, a*x-b*w-c*z+d*y,
            a*y+b*z-c*w-d*x, a*z-b*y+c*x-d*w)


def complex_powers(real, imag, degree):
    a, b = 1, 0
    powers = [(a, b)]
    for _ in range(degree):
        a, b = real*a-imag*b, imag*a+real*b
        powers.append((a, b))
    return powers


@cache
def rotation_coefficients(degree, m, n, sine):
    """Binomial coefficients in the real Wigner rotation formula."""
    def signs(k):
        if k == 0:
            return [] if sine else [(0, 1)]
        return [(-k, 1), (k, (-1)**(k+sine))]

    coefficients = [0]*(degree+1)
    for h, first in signs(m):
        for k, second in signs(n):
            i, j = degree+h, degree+k
            for t in range(max(0, i-j), min(i, 2*degree-j)+1):
                index = (j-i+2*t)//2
                coefficients[index] += (first*second*(-1)**t *
                                        comb(2*degree-j, t)*comb(j, i-t))
    return tuple(coefficients)


def binomial_norm(degree, m):
    return comb(2*degree, degree+m)*(2 if m else 1)


def add_edge(blocks, quaternion, weight, degree):
    w, x, y, z = quaternion
    a, b = w*w+z*z, x*x+y*y
    if a*b == 0:
        raise ValueError("The certificate requires nonparallel edges")
    gap_squared = Fraction(4*x*x*z*z, a*b)
    if gap_squared < GAP**2:
        raise ValueError(f"Edge fails clearance: {quaternion}")
    alpha = complex_powers(x*z+w*y, y*z-w*x, degree)
    gamma = complex_powers(w*y-x*z, y*z+w*x, degree)

    for (l, orders), block in blocks.items():
        basis = [a**(l-t)*b**t for t in range(l+1)]

        def unscaled(m, n):
            def polynomial(parity):
                return sum(u*v for u,v in zip(basis, rotation_coefficients(l,m,n,parity)))
            value = alpha[m][0]*gamma[n][0]*polynomial(l%2)
            if m*n:
                value -= alpha[m][1]*gamma[n][1]*polynomial(1-l%2)
            return comb(2*l,l+n)*value

        for i, m in enumerate(orders):
            for j in range(i, len(orders)):
                n = orders[j]
                scale_factor = isqrt(binomial_norm(l,m))*isqrt(binomial_norm(l,n))
                denominator = 2*scale_factor*(a+b)**l*(a*b)**((m+n)//2)
                numerator = unscaled(m,n)+unscaled(n,m)
                block[i][j] += weight*((SCALE*numerator)//denominator)
    return gap_squared


def check_positive(matrix):
    """Symmetric elimination using only the lower triangle."""
    for i in range(len(matrix)):
        pivot = matrix[i][i]
        if pivot <= 0:
            raise ValueError(f"Nonpositive pivot at index {i}")
        for j in range(i+1, len(matrix)):
            ratio = matrix[j][i]/pivot
            for k in range(j, len(matrix)):
                matrix[k][j] -= ratio*matrix[k][i]


def verify(data):
    degree, arity, atoms = data["degree"], data["arity"], data["atoms"]
    if type(degree) is not int or degree < 1 or type(arity) is not int or arity < 2 or not atoms:
        raise ValueError("Invalid degree, arity, or empty atom list")
    blocks = {}
    for l in range(1, degree+1):
        for parity in (0, 1):
            orders = tuple(m for m in range(l%2, l+1) if m%2 == parity)
            if orders:
                blocks[l,orders] = [[0]*len(orders) for _ in orders]

    minimum = Fraction(4)
    total = 0
    for atom in atoms:
        poses, weight = atom[:-1], atom[-1]
        if len(poses) != arity-1 or type(weight) is not int or weight < 1:
            raise ValueError("Invalid collection of frames or weight")
        if any(len(q) != 4 or any(type(x) is not int for x in q) or not any(q) for q in poses):
            raise ValueError("Invalid homogeneous quaternion")
        for p,q in combinations([(1,0,0,0), *poses], 2):
            minimum = min(minimum, add_edge(blocks, relative(p,q), weight, degree))
        total += weight

    edge_weight = total*comb(arity,2)
    for (l, orders), block in blocks.items():
        k = len(orders)
        matrix = [[Fraction(block[min(i,j)][max(i,j)], edge_weight*SCALE)
                   for j in range(k)] for i in range(k)]
        for i, m in enumerate(orders):
            b = binomial_norm(l,m)
            matrix[i][i] += (Fraction(1,8)-MARGIN)*Fraction(b, isqrt(b)**2) - Fraction(k,SCALE)
        check_positive(matrix)
    print(f"Checked {len(atoms)} atoms of {arity} lines and every block through degree {degree}.")
    print(f"Minimum squared clearance {minimum}. Certified moment margin > {MARGIN}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", nargs="*", type=Path)
    names = parser.parse_args().certificates
    for name in names or sorted(Path(__file__).parent.glob("degree12-*.json")):
        verify(json.loads(name.read_text()))
