"""Emit the exact generic nine-axis search in 24 real Cayley coordinates."""

import argparse
import hashlib
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from pathlib import Path

from genericize import cross, decode_vec, dot, signed_projection_numerator

MASK_DIGEST = "86b1ce364d1237685149f6de96ca31d60c7e07dbef3e38dbd53bde9aed37ff75"


def class_mask(path, index):
    if not 0 <= index < 1024:
        raise ValueError("class ID must be in 0..1023")
    masks = [int(line) for line in path.read_text().splitlines()]
    if (len(masks) != 1024 or masks != sorted(set(masks))
            or not all(0 <= mask < (1 << 36) for mask in masks)):
        raise ValueError("expected 1,024 strictly increasing decimal 36-bit masks")
    normalized = "".join(f"{mask}\n" for mask in masks).encode("ascii")
    if hashlib.sha256(normalized).hexdigest() != MASK_DIGEST:
        raise ValueError("mask file does not match the repository enumerator's canonical output")
    return masks[index]


def quaternion_frame(q):
    """Columns two and three, matching PR #4's packing-witness/verify.py."""
    if len(q) != 4 or any(type(x) is not int for x in q) or not any(q):
        raise ValueError("expected four integer quaternion entries, not all zero")
    a, b, c, d = q
    norm2 = dot(q, q)
    foot = (2*(b*c-a*d), a*a-b*b+c*c-d*d, 2*(c*d+a*b))
    direction = (2*(b*d+a*c), 2*(c*d-a*b), a*a-b*b-c*c+d*d)
    return tuple(tuple(Fraction(x, norm2) for x in v) for v in (foot, direction))


def canonical_frames(frames):
    """Return a canonical Eulerian graph and frames realizing it, up to reflection."""
    pairs = list(combinations(range(9), 2))
    numerators = [signed_projection_numerator(frames[i], frames[j]) for i, j in pairs]
    if any(x == 0 for x in numerators):
        raise ValueError("canonical signs require nonzero signed projections")
    negative = {pair for pair, x in zip(pairs, numerators) if x < 0}
    switch = [sum(i in edge for edge in negative) % 2 for i in range(9)]
    oriented = [(p, tuple(-x for x in u) if switch[i] else u)
                for i, (p, u) in enumerate(frames)]
    graph = {pair for pair in pairs
             if ((pair in negative) ^ switch[pair[0]] ^ switch[pair[1]])}
    fit = None
    for mirror in (False, True):
        edges = set(pairs)-graph if mirror else graph
        degree = [sum(i in edge for edge in edges) for i in range(9)]
        groups = [[v for v in range(9) if degree[v] == d] for d in sorted(set(degree))]
        for pieces in product(*(permutations(group) for group in groups)):
            order = sum(pieces, ())
            mask = sum(1 << (j*(j-1)//2+i) for i, j in pairs
                       if tuple(sorted((order[i],order[j]))) in edges)
            if fit is None or mask < fit[0]:
                fit = mask, mirror, order
    mask, mirror, order = fit
    result = [oriented[i] for i in order]
    if mirror:
        result = [(tuple(-x for x in p), u) for p, u in result]
    return mask, result


def pinned_coordinates(path, canonical=False):
    data = json.loads(path.read_text())
    if isinstance(data, dict):
        frames = [quaternion_frame(q) for q in data["quaternions"]]
    else:
        frames = [(decode_vec(row["foot"]), decode_vec(row["direction"])) for row in data]
    if len(frames) != 9:
        raise ValueError("pin file must contain nine frames")
    for p, u in frames:
        if (dot(p, p), dot(u, u), dot(p, u)) != (1, 1, 0):
            raise ValueError("pinned frame is not an orthonormal tangent frame")
    if canonical:
        _, frames = canonical_frames(frames)
    axes = [(p, u, cross(p, u)) for p, u in frames]
    coordinates = []
    for i, axis in enumerate(axes[1:], 1):
        r = [[dot(a, v) for v in axis] for a in axes[0]]
        den = 1+sum(r[j][j] for j in range(3))
        if den == 0:
            raise ValueError(f"frame {i} is outside the Cayley chart relative to frame 0")
        coordinates.append(((r[2][1]-r[1][2])/den, (r[0][2]-r[2][0])/den,
                            (r[1][0]-r[0][1])/den))
    return coordinates


def smt_fraction(x):
    num = str(abs(x.numerator))
    expr = num if x.denominator == 1 else f"(/ {num} {x.denominator})"
    return expr if x >= 0 else f"(- {expr})"


def smt_dot(u, v):
    return "(+ " + " ".join(f"(* {a} {b})" for a, b in zip(u, v)) + ")"


def smt_cross(u, v):
    return [f"(- (* {u[(k+1)%3]} {v[(k+2)%3]}) (* {u[(k+2)%3]} {v[(k+1)%3]}))"
            for k in range(3)]


def names(letter, index):
    return [f"{letter}{index}_{k}" for k in range(3)]


def rot_columns(i):
    x, y, z = (f"{v}{i}" for v in "xyz")
    xx, yy, zz = (f"(* {a} {a})" for a in (x, y, z))
    def off(a, b, v, sign):
        return f"(* 2 ({sign} (* {a} {b}) {v}))"

    u = (off(x, y, z, "-"), f"(- (+ 1 {yy}) (+ {xx} {zz}))", off(y, z, x, "+"))
    m = (off(x, z, y, "+"), off(y, z, x, "-"), f"(- (+ 1 {zz}) (+ {xx} {yy}))")
    return f"(+ 1 {xx} {yy} {zz})", u, m


def emit(threshold, mask=None, pins=None, values=False):
    """Use the endpoint decision window when threshold is None."""
    lines = ["(set-logic QF_NRA)"]
    if values:
        lines.append("(set-option :produce-models true)")

    def define(key, expr):
        lines.append(f"(define-fun {key} () Real {expr})")

    if threshold is None:
        lines.append("(declare-const y Real)")
        lines.append("(assert (< 0 y 1))")
        previous = "(/ 1 2)"
        for i in range(1, 123):
            error = f"e_{i}"
            lines.append(f"(declare-const {error} Real)")
            lines.append(f"(assert (< 0 {error} (* {previous} {previous})))")
            previous = error
        define("residual", "(+ (* y y) (- (* 4 y)) 2)")
        lines.append(f"(assert (< 0 residual {previous}))")
        # e_122 < e_3 < (1/2)^8. Exposing this consequence lets the solver
        # reject distant pinned clearances without processing the full chain.
        lines.append("(assert (< residual (/ 1 256)))")

    for i in range(9):
        if i == 0:
            h, u, m = "1", ("0", "1", "0"), ("0", "0", "1")
        else:
            for j, symbol in enumerate("xyz"):
                key = f"{symbol}{i}"
                if pins is None:
                    lines.append(f"(declare-const {key} Real)")
                else:
                    define(key, smt_fraction(pins[i-1][j]))
            h, u, m = rot_columns(i)
        define(f"h{i}", h)
        for letter, components in (("u", u), ("m", m)):
            for key, expr in zip(names(letter, i), components):
                define(key, expr)

    for i, j in combinations(range(9), 2):
        b, v, h = (f"{s}{i}_{j}" for s in ["b","v","h"])
        define(b, f"(+ {smt_dot(names('m',i),names('u',j))} {smt_dot(names('u',i),names('m',j))})")
        define(v, smt_dot(names("u",i), names("u",j)))
        define(h, f"(* h{i} h{j})")
        denominator = f"(- (* {h} {h}) (* {v} {v}))"
        if threshold is None:
            lines.append(f"(assert (> (* {b} {b}) (* y {denominator})))")
        else:
            lines.append(f"(assert (> (* {threshold.denominator**2} {b} {b}) "
                         f"(* {threshold.numerator**2} {denominator})))")
        if mask is not None:
            negative = mask & (1 << (j*(j-1)//2+i))
            lines.append(f"(assert ({'<' if negative else '>'} {b} 0))")
    for i, j, k in combinations(range(9), 3):
        det = smt_dot(names("u",i), smt_cross(names("u",j), names("u",k)))
        lines.append(f"(assert (distinct {det} 0))")
    lines.append("(check-sat)")
    if values:
        terms = " ".join(f"{s}{i}" for i in range(1,9) for s in "xyz")
        if threshold is None:
            terms += " y"
        lines.append(f"(get-value ({terms}))")
    return "\n".join(lines)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--threshold", type=Fraction, default=Fraction(153,200),
                      help="strict rational clearance (default: 153/200)")
    mode.add_argument("--decide-insertion", action="store_true",
                      help="use the exact octagonal insertion decision window")
    parser.add_argument("--class-id", type=int, help="zero-based canonical sign ID")
    parser.add_argument("--masks", type=Path, help="mask list from enumerate_chiralities --up-to-reflection")
    parser.add_argument("--pin", type=Path, help="rational frames or PR #4 integer quaternion witness")
    parser.add_argument("--get-values", action="store_true", help="ask the solver for a SAT assignment")
    args = parser.parse_args()
    if not 0 < args.threshold < 2:
        parser.error("threshold must be strictly between zero and two")
    if (args.class_id is None) != (args.masks is None):
        parser.error("use --class-id and --masks together")
    try:
        mask = class_mask(args.masks, args.class_id) if args.class_id is not None else None
        pins = pinned_coordinates(args.pin, canonical=mask is not None) if args.pin else None
    except (OSError, ValueError, KeyError, TypeError) as err:
        parser.error(str(err))
    threshold = None if args.decide_insertion else args.threshold
    print(emit(threshold, mask, pins, args.get_values), end="")


if __name__ == "__main__":
    main()
