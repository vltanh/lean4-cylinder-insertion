"""Certify that a nine-axis packing at 153/200 has |u_i · u_j| > 39/50."""

from fractions import Fraction

import sympy as sp

import verify
from polynomial import compose_xy


def check_rectangle(polynomial, zbound):
    stack = [(0, verify.bernstein(polynomial, zbound))]
    visited = 0
    maximum_depth = 0
    while stack:
        depth, coefficients = stack.pop()
        visited += 1
        maximum_depth = max(maximum_depth, depth)
        if coefficients.min() > 0:
            continue
        if depth >= 90:
            raise ValueError('The direction certificate did not establish strict positivity')
        left, right = verify.split(coefficients, depth % 3)
        stack.extend(((depth+1, left), (depth+1, right)))
    print('Boxes', visited, 'maximum depth', maximum_depth)


def check_direction():
    verify.PREC = 1 << 44
    # In the ordered region y-x ≥ 153/200, use t=(y-x)/2 and
    # s=(x+y)/2. Then t ranges from 153/400 to 1, with |s| ≤ 1-t.
    t = sp.Rational(553, 800) + sp.Rational(247, 800)*verify.X
    s = (1-t)*verify.Y
    x, y = verify.poly(s-t), verify.poly(s+t)
    for polynomial in verify.generate('nine-direction-39-50.json', 9):
        check_rectangle(compose_xy(polynomial, x, y), Fraction(39, 50))


if __name__ == '__main__':
    check_direction()
