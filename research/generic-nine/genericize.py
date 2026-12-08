"""Perturb rational unit tangent frames while preserving their feet.

Input JSON is a list of objects with length-three `foot` and `direction` fields.
Components must be integers or rational strings. An optional `twist` field (+1
or -1, default +1) selects a common sense for an original parallel class.
Output frames have the same format. All arithmetic and sign tests are exact.
"""

import argparse
import json
import sys
from fractions import Fraction as F
from itertools import combinations


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y*w-z*v, z*u-x*w, x*v-y*u)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def signed_projection_numerator(a, b):
    return dot(sub(a[0], b[0]), cross(a[1], b[1]))


def parallel(u, v):
    return not any(cross(u, v))


def clearance_squared(a, b):
    chord = sub(a[0], b[0])
    normal = cross(a[1], b[1])
    if any(normal):
        return F(dot(chord, normal)**2, dot(normal, normal))
    return dot(chord, chord)


def signed(x):
    return (x > 0) - (x < 0)


def distance_change_small(a2, b2, eps):
    # |sqrt(a2)-sqrt(b2)| < eps; the sign guard precedes squaring.
    residual = a2+b2-eps**2
    return residual < 0 or residual**2 < 4*a2*b2


def validate(frames, signs):
    if len(frames) < 3 or len(signs) != len(frames):
        raise ValueError("supply at least three frames and one twist sign per frame")
    for (p, u), e in zip(frames, signs):
        if (len(p), len(u)) != (3, 3) or (dot(p, p), dot(u, u), dot(p, u)) != (1, 1, 0):
            raise ValueError("each foot and direction must be perpendicular unit triples")
        if e not in (-1, 1):
            raise ValueError("twist must equal +1 or -1")
    for i, j in combinations(range(len(frames)), 2):
        if clearance_squared(frames[i], frames[j]) <= 0:
            raise ValueError("input must have positive clearance")
        if parallel(frames[i][1], frames[j][1]) and signs[i] != signs[j]:
            raise ValueError("assign the same twist to all members of one parallel class")


def turn(p, u, h):
    # Half-angle rotation through angle 2 atan(h); the result is a rational unit vector.
    w = cross(p, u)
    return tuple(((1-h*h)*x+2*h*y)/(1+h*h) for x, y in zip(u, w))


def greedy_round(frames, signs, step):
    count = len(frames)
    budget = 1+max(count-1, (count-1)*(count-2)//2)
    axes = []
    for i, (p, u) in enumerate(frames):
        future = [q for q, _ in frames[i+1:] if not parallel(p, q)]
        previous_normals = [cross(v, w) for (_, v), (_, w) in combinations(axes, 2)]
        for j in range(budget):
            h = signs[i]*step + F(j, budget)*step**2
            v = turn(p, u, h)
            if any(dot(v, q) == 0 for q in future):
                continue
            if i == 1 and parallel(axes[0][1], v):
                continue
            if any(dot(v, normal) == 0 for normal in previous_normals):
                continue
            axes.append((p, v))
            break
        else:
            raise AssertionError("the greedy direction bound failed")
    return axes


def genericize(frames, eps, signs):
    validate(frames, signs)
    if eps <= 0:
        raise ValueError("epsilon must be positive")
    pairs = list(combinations(range(len(frames)), 2))
    before = [clearance_squared(frames[i], frames[j]) for i, j in pairs]
    expected = []
    for i, j in pairs:
        u, v = frames[i][1], frames[j][1]
        sign = (-signs[i]*signed(dot(u, v)) if parallel(u, v)
                else signed(signed_projection_numerator(frames[i], frames[j])))
        expected.append(sign)
    step = F(1, 16)
    rounds = 0
    while True:
        result = greedy_round(frames, signs, step)
        rounds += 1
        if all(distance_change_small(old, clearance_squared(result[i], result[j]), eps)
               and signed(signed_projection_numerator(result[i], result[j])) == desired
               for (i, j), old, desired in zip(pairs, before, expected)):
            break
        step /= 2
    for (p, u), (q, v) in zip(frames, result):
        if p != q or (dot(v, v), dot(q, v)) != (1, 0):
            raise AssertionError("fixed-foot frame check failed")
    for (_, u), (_, v), (_, w) in combinations(result, 3):
        if dot(u, cross(v, w)) == 0:
            raise AssertionError("genericity check failed")
    return result, rounds


def decode_vec(v):
    if not isinstance(v, list) or len(v) != 3 or any(type(x) not in (int, str) for x in v):
        raise ValueError("coordinates must be integer or rational-string triples")
    return tuple(F(x) for x in v)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="JSON frames file, or '-' for standard input")
    parser.add_argument("--epsilon", type=F, required=True, help="positive rational tolerance for each distance")
    args = parser.parse_args()
    if args.input == "-":
        data = json.load(sys.stdin)
    else:
        with open(args.input, encoding="utf-8") as stream:
            data = json.load(stream)
    frames = [(decode_vec(a["foot"]), decode_vec(a["direction"])) for a in data]
    signs = [a.get("twist", 1) for a in data]
    result, rounds = genericize(frames, args.epsilon, signs)
    print(f"Verified every pair and triple in {rounds} round(s).", file=sys.stderr)
    print(json.dumps([{"foot": list(map(str, p)), "direction": list(map(str, u)), "twist": e}
                      for (p, u), e in zip(result, signs)], indent=2))


if __name__ == "__main__":
    main()
