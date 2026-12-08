"""Bound the 11-edge clearance inequality for all cone inclinations."""
from fractions import Fraction as Q
from math import factorial, isqrt

SCALE = 10**10
STEPS = 512
EDGES = ((0, 1, 5), (1, 2, 5), (2, 3, 5), (3, 4, 5), (4, 5, 5),
         (0, 6, 4), (5, 8, 4), (0, 7, 3), (5, 7, 3),
         (6, 7, -6), (7, 8, -6))


def atan_bounds(q):
    def partial(n):
        return sum((-1)**k*Q(1, (2*k+1)*q**(2*k+1)) for k in range(n))
    return partial(16), partial(17)


def tangent_bounds(deg):
    al, ah = atan_bounds(5)
    bl, bh = atan_bounds(239)
    lo, hi = (16*al-4*bh)*deg/180, (16*ah-4*bl)*deg/180
    def partial(x, odd, n):
        return sum((-1)**k*x**(2*k+odd)/factorial(2*k+odd) for k in range(n))
    sin_lo, sin_hi = partial(lo, 1, 10), partial(hi, 1, 11)
    cos_lo, cos_hi = partial(hi, 0, 10), partial(lo, 0, 11)
    if cos_lo <= 0:
        raise ValueError("Angle lies outside the acute chart")
    lower, upper = sin_lo/cos_hi, sin_hi/cos_lo
    return Q(lower*SCALE//1, SCALE), Q(-(-upper*SCALE//1), SCALE)


def normal_at(value):
    """Enclose (1,v)/sqrt(1+v^2) in units of 1/SCALE."""
    a, b = value.denominator, value.numerator
    squared = a*a + b*b
    def bounds(x):
        q = SCALE*x
        lower = isqrt(q*q//squared)
        return lower, lower + int(q*q != lower*lower*squared)
    return bounds(a), bounds(b)


def check(degrees=0):
    tangents = {}
    for d in range(1, 5):
        tangents[d] = (tangent_bounds(20*d-degrees)[0],
                       tangent_bounds(20*d+degrees)[1])
    best = 0
    weight = sum(abs(w) for _, _, w in EDGES)
    for k in range(STEPS):
        rays = {}
        for d, (lo, hi) in tangents.items():
            a0, b0 = normal_at(lo*k/STEPS)
            a1, b1 = normal_at(hi*(k+1)/STEPS)
            rays[d] = a1[0], a0[1], b0[0], b1[1]
        hulls = [[0]*4 for _ in range(9)]
        def add(h, value, start, stop, base):
            h[base] += min(value*start, value*stop)
            h[base+1] += max(value*start, value*stop)
        for i, j, w in EDGES:
            r = j - i
            a, b, c, d = rays[min(r, 9-r)]
            oriented = w if r <= 4 else -w
            add(hulls[i], oriented, a, b, 0)
            add(hulls[j], -oriented, a, b, 0)
            add(hulls[i], w, c, d, 2)
            add(hulls[j], w, c, d, 2)
        total = 0
        for a, b, c, d in hulls:
            square = max(a*a, b*b)+max(c*c, d*d)
            root = isqrt(square)
            total += root+int(root*root < square)
        best = max(best, total)
    return Q(best, weight*SCALE)


if __name__ == "__main__":
    expected = (Q(29975518283, 42500000000), Q(187629992149, 255000000000))
    for degrees, reference in enumerate(expected):
        bound = check(degrees)
        if bound != reference:
            raise ValueError(f"Unexpected interval maximum {bound}")
        print(f"Azimuth tolerance {degrees} degrees, clearance at most {bound}.")
    if expected[1]+2*(Q(1, 75)+Q(1, 1000)) >= Q(153, 200):
        raise ValueError("Insufficient margin for direction perturbations")
