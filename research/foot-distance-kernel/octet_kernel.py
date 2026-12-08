"""Check a positive degree-three rotation kernel on archived eight-line packings."""
import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, gcd, isqrt
from pathlib import Path

from check_frame_moments import binomial_norm, complex_powers, relative, rotation_coefficients


# Coefficients in the diagonal congruence basis of check_frame_moments.py.
KERNEL = (
    (1, (1,), ((357537,),)),
    (2, (0, 2), ((765, 6109), (6109, 48911))),
    (3, (1, 3), ((8516, -27352), (-27352, 87875))),
)


def load(path):
    return json.loads(path.read_text())


def product(p, q):
    a, b, c, d = p
    return relative((a, -b, -c, -d), q)


def from_x_foot(poses):
    return [(w, -y, x, z) for w, x, y, z in poses]


def primitive(q):
    den = gcd(*q)
    sign = 1 if next(x for x in q if x) > 0 else -1
    return tuple(x//den*sign for x in q)


@cache
def clears(q):
    w, x, y, z = q
    a, b = w*w+z*z, x*x+y*y
    if a*b:
        num, den = 4*x*x*z*z, a*b
    else:
        num, den = 4*(x*x+z*z), a+b
    t = 2*den-num
    return t <= 0 or t*t <= 2*den*den


@cache
def kernel_value(q):
    w, x, y, z = q
    a, b = w*w+z*z, x*x+y*y
    if a and b:
        alpha = complex_powers(x*z+w*y, y*z-w*x, 3)
        gamma = complex_powers(w*y-x*z, y*z+w*x, 3)
        angular_denominator = a*b
    else:
        # Choose alpha=0 and take the continuous limit at beta=0 or pi.
        alpha = complex_powers(1, 0, 3)
        gamma = complex_powers(w*w-z*z, 2*w*z, 3) if a else complex_powers(y*y-x*x, 2*x*y, 3)
        angular_denominator = None

    total = Fraction()
    for degree, orders, matrix in KERNEL:
        basis = [a**(degree-t)*b**t for t in range(degree+1)]
        for i, m in enumerate(orders):
            for j, n in enumerate(orders):
                def polynomial(sine):
                    return sum(v*h for v,h in zip(basis, rotation_coefficients(degree, m, n, sine)))
                v = alpha[m][0]*gamma[n][0]*polynomial(degree%2)
                if m*n:
                    v -= alpha[m][1]*gamma[n][1]*polynomial(1-degree%2)
                scale = isqrt(binomial_norm(degree,m))*isqrt(binomial_norm(degree,n))
                angle_scale = (angular_denominator**((m+n)//2)
                               if angular_denominator else (a+b)**n)
                total += Fraction(matrix[i][j]*comb(2*degree, degree+n)*v,
                                  scale*(a+b)**degree*angle_scale)
    return total


def candidates(root):
    cls = root/'classification'
    ext = cls/'eight_extensions'
    anchors = load(ext/'eight.json')
    for p in anchors.values():
        yield 'eight atlas', from_x_foot(p)
    for kind, *args in load(ext/'single_edge/witnesses.json').values():
        if kind == 'twin':
            name, gone, negative, scale = args
            base = anchors[name]
            q = product(base[gone], (scale, 0, 1, 1 if negative else -1))
            p = base+[q]
        elif kind == 'anchored':
            name, gone, q = args
            p = anchors[name]+[q]
        elif kind == 'full':
            gone, p = args
        else:
            raise ValueError(kind)
        yield 'single-edge archive', from_x_foot(p)
    for row in load(cls/'chirality/tangent_sign_witnesses.json'):
        yield 'chirality archive', from_x_foot(row['q'])
    for p in load(cls/'halfturn/halfturn_witnesses.json').values():
        yield 'half-turn archive', from_x_foot(p)
    yield 'homogeneous archive', from_x_foot(load(cls/'homogeneous/relaxed.json'))


def moment_size():
    total = Fraction()
    for degree, orders, matrix in KERNEL:
        if matrix[0][0] <= 0:
            raise ValueError('Indefinite kernel')
        if len(orders) == 2 and matrix[0][0]*matrix[1][1] <= matrix[0][1]**2:
            raise ValueError('Indefinite kernel')
        for i,m in enumerate(orders):
            b = binomial_norm(degree,m)
            total += Fraction(matrix[i][i]*b, isqrt(b)**2)
    if total != kernel_value((1,0,0,0)):
        raise ValueError('Identity normalization failed')
    return total


def sqrt_upper(value, scale=10**6):
    scaled=value*scale**2
    n=isqrt(scaled.numerator//scaled.denominator)
    return Fraction(n+(n*n<scaled),scale)


def rotation_radius(maximum):
    weighted=sum(degree**2*matrix[i][i]*Fraction(binomial_norm(degree,m),isqrt(binomial_norm(degree,m))**2)
                 for degree,orders,matrix in KERNEL for i,m in enumerate(orders))
    lipschitz=sqrt_upper(weighted/moment_size())
    headroom=1-sqrt_upper(maximum)
    if headroom<=0:return Fraction(0)
    # Round strictly below the available margin, in units of 1/10000 radian.
    limit=headroom*10000/(8*lipschitz)
    return Fraction(max(0,limit.__ceil__()-1),10000)


def check(stream):
    trace = moment_size()
    counts = {}
    maximum = None
    for name, poses in stream:
        count = counts.setdefault(name, [0, 0])
        pairs = {(i,j): primitive(relative(poses[i],poses[j]))
                 for i,j in combinations(range(len(poses)), 2)}
        for subset in combinations(range(len(poses)), 8):
            count[0] += 1
            edges = [pairs[k] for k in combinations(subset, 2)]
            if not all(clears(q) for q in edges):
                continue
            count[1] += 1
            norm = 8+2*sum(kernel_value(q) for q in edges)/trace
            if maximum is None or norm > maximum:
                maximum = norm
            if norm >= 1:
                witness = json.dumps([poses[i] for i in subset])
                raise ValueError(f'Octet violates the proposed bound in {name}: {witness}')
    for name,(tested,eligible) in counts.items():
        print(f'{name}: {eligible} of {tested} octets meet the exact clearance')
    if maximum is None:
        raise ValueError('No eligible octet')
    upper = (maximum*1000000).__ceil__()
    print(f'Maximum normalized squared moment size lies in ({upper-1}/1000000, {upper}/1000000].')
    print(f'All eight frames may rotate independently by up to {rotation_radius(maximum)} radians while retaining the strict moment bound.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repository', type=Path)
    parser.add_argument('controls', type=Path, nargs='*',
                        help='Additional JSON objects or lists of objects with integer quaternions in the y-foot convention.')
    args = parser.parse_args()
    def samples():
        if args.repository.is_file():
            from zipfile import ZipFile, Path as ZipPath
            with ZipFile(args.repository) as archive:
                yield from candidates(ZipPath(archive))
        else:
            yield from candidates(args.repository)
        for path in args.controls:
            data = load(path)
            for obj in data if isinstance(data,list) else [data]:
                yield path.name, obj['quaternions']
    check(samples())
