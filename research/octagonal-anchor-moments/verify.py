"""Verify a two-point harmonic obstruction with fixed 45-degree parallel anchors."""
import argparse
import json
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "foot-distance-kernel"))
from check_frame_moments import (binomial_norm, check_positive, complex_powers,
                                 relative, rotation_coefficients)

SCALE = 10**16
MARGIN = Fraction(1, 100000)


def sqrt_bounds(value):
    """Rational enclosing endpoints, valid also for a perfect square."""
    denominator = 10**40
    numerator = isqrt(value.numerator * denominator**2 // value.denominator)
    return (Fraction(numerator, denominator),
            Fraction(numerator + 1, denominator))


def squared_pair_distance(quaternion):
    w, x, y, z = quaternion
    denominator = (w*w + z*z) * (x*x + y*y)
    if not denominator:
        raise ValueError("Expected skew outside lines")
    return Fraction(4*x*x*z*z, denominator)


def anchor_distance_floor(quaternion, cosines, sines):
    """Bound squared distances to both anchors at azimuths +/- pi/8."""
    w, x, y, z = quaternion
    xz, yz, zx = 2*(x*z+w*y), 2*(y*z-w*x), 2*(x*z-w*y)
    normal_squared = xz*xz + yz*yz
    if not normal_squared:
        raise ValueError("Expected an outsider skew to the anchors")
    result = []
    for sign in (-1, 1):
        heights = [xz*c + sign*yz*s + zx for c in cosines for s in sines]
        absolute_floor = max(min(heights), -max(heights), 0)
        result.append(absolute_floor**2 / normal_squared)
    return min(result)


def rotation_block(degree, orders, quaternion):
    """Floor scaled matrix entries in the rational harmonic normalization."""
    w, x, y, z = quaternion
    a, b = w*w + z*z, x*x + y*y
    if not a*b:
        raise ValueError("Rotation is outside the certificate chart")
    alpha = complex_powers(x*z + w*y, y*z - w*x, degree)
    gamma = complex_powers(w*y - x*z, y*z + w*x, degree)
    powers = [a**(degree-t)*b**t for t in range(degree+1)]

    def entry(m, n):
        def polynomial(parity):
            coefficients = rotation_coefficients(degree, m, n, parity)
            return sum(value*coef for value, coef in zip(powers, coefficients))
        value = alpha[m][0]*gamma[n][0]*polynomial(degree % 2)
        if m*n:
            value -= alpha[m][1]*gamma[n][1]*polynomial(1-degree % 2)
        norm = isqrt(binomial_norm(degree, m))*isqrt(binomial_norm(degree, n))
        denominator = norm * (a+b)**degree * (a*b)**((m+n)//2)
        return SCALE*comb(2*degree, degree+n)*value // denominator
    return [[entry(m, n) for n in orders] for m in orders]


def verify(path):
    data = json.loads(path.read_text())
    degree, atoms = data["degree"], data["atoms"]
    if type(degree) is not int or degree < 1 or not atoms:
        raise ValueError("Missing positive degree or atoms")
    for first, second, weight in atoms:
        if type(weight) is not int or weight <= 0:
            raise ValueError("Each weight must be a positive integer")
        for pose in (first, second):
            if len(pose) != 4 or any(type(x) is not int for x in pose) or not any(pose):
                raise ValueError("Invalid homogeneous quaternion")

    lower, upper = sqrt_bounds(Fraction(2))
    cosines = sqrt_bounds((2+lower)/4)[0], sqrt_bounds((2+upper)/4)[1]
    sines = sqrt_bounds((2-upper)/4)[0], sqrt_bounds((2-lower)/4)[1]
    for first, second, weight in atoms:
        distances = [anchor_distance_floor(q, cosines, sines) for q in (first, second)]
        distances.append(squared_pair_distance(relative(first, second)))
        if min(distances) <= 2-lower:
            raise ValueError("An outsider fails strict clearance")
    total = sum(weight for _, _, weight in atoms)
    sectors = 0
    for l in range(1, degree+1):
        for parity in (0, 1):
            orders = [m for m in range(parity, l+1, 2) if m or l%2 == 0]
            size = len(orders)
            if not size:
                continue
            sectors += 1
            dim = 2*size
            moment = [[Fraction(0) for _ in range(dim)] for _ in range(dim)]
            for i, m in enumerate(orders):
                b = binomial_norm(l, m)
                diagonal = Fraction(b, isqrt(b)**2)
                moment[i][i] = diagonal*(1-MARGIN)
                moment[size+i][size+i] = 7*diagonal*(1-MARGIN)
            for first, second, weight in atoms:
                u, v, edge = [rotation_block(l, orders, q)
                              for q in (first, second, relative(first, second))]
                for i in range(size):
                    for j in range(size):
                        mean = Fraction(7*weight*(u[i][j]+v[i][j]), 2*SCALE*total)
                        moment[i][size+j] += mean
                        moment[size+j][i] += mean
                        pair = Fraction(21*weight*(edge[i][j]+edge[j][i]), SCALE*total)
                        moment[size+i][size+j] += pair
            for i in range(dim):
                moment[i][i] -= Fraction(42*dim, SCALE)
            check_positive(moment)
    print(f"Checked {len(atoms)} admissible pairs, {sectors} sectors through "
          f"degree {degree}, and normalized moment margin {MARGIN}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path, nargs="?", default=HERE/"degree12.json")
    verify(parser.parse_args().certificate)
