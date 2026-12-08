"""Certify a closed neighborhood of eight or nine tangency feet for all line directions."""
import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def combine(a, x, b, y):
    return tuple(a * v + b * w for v, w in zip(x, y))


def frame(q):
    if len(q) != 4 or any(type(x) is not int for x in q):
        raise ValueError("Expected four integer quaternion coordinates")
    a, b, c, d = q
    h = dot(q, q)
    v = (a*a + b*b - c*c - d*d, 2*(b*c + a*d), 2*(b*d - a*c))
    p = (2*(b*c - a*d), a*a - b*b + c*c - d*d, 2*(a*b + c*d))
    u = (2*(a*c + b*d), 2*(c*d - a*b), a*a - b*b - c*c + d*d)
    if not h or any(dot(x, x) != h*h for x in (p, u, v)):
        raise ValueError("Invalid frame lengths")
    if any(dot(x, y) for x, y in combinations((p, u, v), 2)):
        raise ValueError("Frame is not orthogonal")
    return h, p, u, v


def length_upper(a, den, endpoints):
    # Upper bound on ||p+aU|| for this orientation interval. U and p are
    # perpendicular. The squared norm of U is convex in the slope coordinate.
    largest = max(dot(u, u) for u in endpoints)
    sq = (a.denominator * den)**2 + a.numerator**2 * largest
    root = isqrt(sq)
    return Fraction(root + (root*root < sq), a.denominator * den)


def exclude(quaternions, threshold, radius, max_depth):
    num_feet = len(quaternions)
    if num_feet not in (8, 9) or threshold <= 0 or not 0 <= radius < 2 or max_depth < 0:
        raise ValueError("Invalid cover parameters")
    frames = list(map(frame, quaternions))
    differences = {}
    for i, j in combinations(range(num_feet), 2):
        h, p, _, _ = frames[i]
        k, q, _, _ = frames[j]
        differences[i,j] = combine(k, p, -h, q)

    @lru_cache(None)
    def directions(i, chart, depth, index):
        h, _, u, v = frames[i]
        n = 2**depth
        if chart:
            u, v = v, u
        endpoints = [combine(n, u, 2*(index + e) - n, v) for e in (0, 1)]
        return n * h, endpoints

    @lru_cache(None)
    def possible(i, x, j, y):
        # A true return retains both boxes. Only the final strict inequality
        # can exclude a pair; choosing different witnesses cannot affect soundness.
        difference = differences[i,j]
        size = frames[i][0] * frames[j][0]  # common foot denominator
        di, us = directions(i, *x)
        dj, vs = directions(j, *y)
        # Use closest line parameters for midpoint directions as a suggestion.
        u, v = combine(1, us[0], 1, us[1]), combine(1, vs[0], 1, vs[1])
        uu, vv, uv = dot(u, u), dot(v, v), dot(u, v)
        det = uu*vv - uv*uv
        if det == 0:
            a = b = Fraction(0)
        else:
            du, dv = dot(difference, u), dot(difference, v)
            a = Fraction(2*di*(uv*dv-vv*du), size*det).limit_denominator(4096)
            b = Fraction(2*dj*(uu*dv-uv*du), size*det).limit_denominator(4096)
        slack = radius * (length_upper(a, di, us) + length_upper(b, dj, vs))
        limit = threshold - slack
        if limit <= 0:
            return True
        common = size * di * dj * a.denominator * b.denominator
        f = common // size
        g = common * a.numerator // (di * a.denominator)
        h = common * b.numerator // (dj * b.denominator)
        for left, right in product(us, vs):
            displacement = tuple(f*t + g*r - h*s for t, r, s in zip(difference, left, right))
            if dot(displacement, displacement)*limit.denominator**2 >= (common*limit.numerator)**2:
                return True
        return False

    def survives(candidates, choices, depth):
        if not candidates:
            if depth == max_depth:
                return True
            # Each chosen chart interval is replaced by its two
            # closed halves. The child search covers their full product.
            children = {i: [(c, depth+1, 2*k+t) for t in (0,1)]
                        for i, (c, _, k) in choices.items()}
            return survives(children, {}, depth+1)
        i = min(candidates, key=lambda v: len(candidates[v]))
        for x in candidates[i]:
            keep = {}
            for j, boxes in candidates.items():
                if j == i:
                    continue
                keep[j] = [y for y in boxes if (possible(i,x,j,y) if i<j else possible(j,y,i,x))]
                if not keep[j]:
                    break
            else:
                if survives(keep, {**choices, i:x}, depth):
                    return True
        return False

    roots = {i: [(0,0,0), (1,0,0)] for i in range(num_feet)}
    excluded = not survives(roots, {}, 0)
    count = possible.cache_info().misses
    possible.cache_clear()
    directions.cache_clear()
    return excluded, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Hull controls JSON or one eight- or nine-quaternion packing')
    parser.add_argument('--threshold', type=Fraction, default=Fraction(153,200))
    parser.add_argument('--radius', type=Fraction, required=True)
    parser.add_argument('--depth', type=int, default=9)
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    if 'quaternions' in data:
        data = {'packing': data['quaternions']}
    if not data:
        raise ValueError("Expected at least one control")
    tests = 0
    for key, quaternions in sorted(data.items()):
        excluded, count = exclude(quaternions, args.threshold, args.radius, args.depth)
        tests += count
        if not excluded:
            print(f'{key} has a surviving orientation box at depth {args.depth}.')
            return 1
    print(f'Excluded {len(data)} closed neighborhoods, chord radius {args.radius}, clearance {args.threshold}, {tests} pair-box tests.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
