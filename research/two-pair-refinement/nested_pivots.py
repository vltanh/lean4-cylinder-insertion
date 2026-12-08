"""Projective tilt ordering for outsiders straddled by a parallel pair."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

RATIO = Fraction(4845, 10000)


@cache
def check_constant():
    """One tangent to each semicircle bounds the ratio on the full interval."""
    d = Fraction(7653, 10000)
    q = 1 - d
    t = Fraction(409, 2000)
    k = RATIO
    scale = 10**8

    def cosine_lower(y):
        radicand = scale**2 * (1 - y*y)
        return Fraction(isqrt(radicand.numerator // radicand.denominator), scale)

    assert 0 < 2*q < d
    root = cosine_lower(q)
    first = cosine_lower(t)
    second = cosine_lower(d+t)
    for x in (-q, q):
        coefficient = (1-k)*x - k*d
        assert coefficient < 0
        upper = (root*coefficient + q*((1-t*x)/first + k*(1-(d+t)*(d+x))/second))
        assert upper < 0
    assert (1/k)**160 > 2**167
    from split_graph import sb
    assert sb(29)[0] > k


def constraints(shape, word, side=True, logs=False):
    """Angular cuts, optionally with declared side angles and negative log-sines."""
    from star import frame
    check_constant()
    kinds, tags = shape.split('-')
    n = len(kinds)
    _, orders = frame(shape, word)
    arcs = set()
    for (a, b), tag in zip(combinations(range(n), 2), map(int, tags)):
        if tag // 2 == 1:
            arcs.add((a, b))
        elif tag // 2 == 2:
            arcs.add((b, a))

    def acute(angle):
        return f'(ite (<= {angle} 90) {angle} (- 180 {angle}))'

    def vertex_angle(i, j, k):
        first, last = sorted((orders[i][j][0], orders[i][k][0]))
        return acute(f'(- z{i}_{last} z{i}_{first})')

    result = []
    for a, b in sorted(arcs):
        if kinds[b] == '3':
            continue
        for c in range(n):
            if c == b or (a, c) not in arcs or (c, b) in arcs:
                continue
            # The angle and side opposite 'small' are the smaller ones.
            small, large = (c, b) if (b, c) in arcs else (b, c)
            small_angle = vertex_angle(small, a, large)
            large_angle = vertex_angle(large, a, small)
            result.append(f'(assert (< (* 10000 {small_angle}) (* 4845 {large_angle})))')
            s, t = sorted((a, large))
            u, v = sorted((a, small))
            if side:
                small_side, large_side = acute(f'side{s}{t}'), acute(f'side{u}{v}')
                result.append(f'(assert (< {small_side} 29))')
                result.append(f'(assert (< (* 10000 {small_side}) (* 4845 {large_side})))')
            if logs:
                result.append(f'(assert (> (* 10 (- mL{s}_{t} mL{u}_{v})) 167))')
    return '\n'.join(result)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'reflected-doublet-cells'))
    check_constant()
    print('Verified the nested-pair sine ratio bound 0.4845.')
