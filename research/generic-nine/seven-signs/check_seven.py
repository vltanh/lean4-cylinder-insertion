"""Verify rational, generic seven-axis arrangements for all switching types."""

from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
import json


EDGES = [(i, j) for j in range(7) for i in range(j)]
ALL_EDGES = (1 << len(EDGES)) - 1


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w - z*v, z*u - x*w, x*v - y*u


def frame(quaternion):
    w, x, y, z = quaternion
    h = dot(quaternion, quaternion)
    p = (2*(x*y - w*z), w*w - x*x + y*y - z*z, 2*(y*z + w*x))
    u = (2*(x*z + w*y), 2*(y*z - w*x), w*w - x*x - y*y + z*z)
    assert h > 0 and dot(p, p) == dot(u, u) == h*h and dot(p, u) == 0
    return h, p, u


def clearance(mask, quaternions):
    assert len(quaternions) == 7
    frames = list(map(frame, quaternions))
    for (_, _, u), (_, _, v), (_, _, w) in combinations(frames, 3):
        assert dot(u, cross(v, w)) != 0
    minimum = Fraction(4)
    for bit, (i, j) in enumerate(EDGES):
        h, p, u = frames[i]
        k, s, v = frames[j]
        normal = cross(u, v)
        offset = [k*a - h*b for a, b in zip(p, s)]
        signed = dot(offset, normal)
        assert signed != 0 and (signed < 0) == bool(mask & (1 << bit))
        squared = Fraction(signed**2, (h*k)**2 * dot(normal, normal))
        minimum = min(minimum, squared)
    return minimum


def edge_bit(i, j):
    i, j = sorted((i, j))
    return 1 << (j*(j - 1)//2 + i)


def check_cover(masks):
    covered = set()
    relabels = [[edge_bit(p[i], p[j]) for i, j in EDGES]
                for p in permutations(range(7))]
    for mask in masks:
        assert 0 <= mask <= ALL_EDGES
        for vertex in range(7):
            degree = sum(bool(mask & (1 << bit)) for bit, edge in enumerate(EDGES)
                         if vertex in edge)
            assert degree % 2 == 0
        edges = [bit for bit in range(len(EDGES)) if mask & (1 << bit)]
        orbit = {sum(relabel[bit] for bit in edges) for relabel in relabels}
        orbit |= {word ^ ALL_EDGES for word in orbit}
        assert covered.isdisjoint(orbit)
        covered.update(orbit)
    assert len(covered) == 2**15


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    path = Path(__file__).with_name("seven-witnesses.json")
    records = json.loads(path.read_text())
    masks = [mask for mask, _ in records]
    assert len(masks) == 27
    check_cover(masks)
    squared, index = min((clearance(mask, q), index)
                         for index, (mask, q) in enumerate(records))
    assert squared > Fraction(383, 500)**2
    assert (2 - Fraction(383, 500)**2)**2 < 2
    print(f"Verified {len(records)} generic types covering {2**15} Eulerian masks.")
    print(f"Least squared pair clearance {squared}, at index {index}.")


if __name__ == "__main__":
    main()
