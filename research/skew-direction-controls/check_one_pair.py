"""Verify projective exclusions with one parallel pair and seven singleton directions."""

from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_projective import EDGES, bounds, cross, dot

HERE = Path(__file__).resolve().parent
TRIPLES = sorted(combinations(range(8), 3), key=lambda t: sum(1 << i for i in t))
ALL_EDGES = (1 << len(EDGES)) - 1


def mask_bit(mask, i, j):
    if j < i:
        i, j = j, i
    return (mask >> (j * (j - 1) // 2 + i)) & 1


def eulerian(mask):
    odd = [sum(mask_bit(mask, i, j) for j in range(9) if i != j) % 2 for i in range(9)]
    for i, j in EDGES:
        mask ^= (odd[i] ^ odd[j]) << (j * (j - 1) // 2 + i)
    return mask


def isomorphic(left, right):
    def degrees(mask):
        return [sum(mask_bit(mask, i, j) for j in range(9) if i != j) for i in range(9)]
    a, b = degrees(left), degrees(right)
    if sorted(a) != sorted(b):
        return False
    options = [[j for j in range(9) if b[j] == a[i]] for i in range(9)]
    order = sorted(range(9), key=lambda i: len(options[i]))
    image = {}

    def extend(depth):
        if depth == len(order):
            return True
        i = order[depth]
        for j in options[i]:
            if j in image.values() or any(mask_bit(left, i, k) != mask_bit(right, j, v)
                                          for k, v in image.items()):
                continue
            image[i] = j
            if extend(depth + 1):
                return True
            del image[i]
        return False

    return extend(0)


def expand(shape):
    kinds, codes = shape.split('-')
    if kinds not in ('03333333', '13333333') or len(codes) != 28:
        raise ValueError('Invalid single-pair grouping')
    tags = dict(zip(combinations(range(8), 2), map(int, codes)))
    if any(v not in range(4 if a == 0 else 2) for (a, b), v in tags.items()):
        raise ValueError('Invalid crossing at a singleton')
    if (kinds[0] == '1') != any(v >= 2 for v in tags.values()):
        raise ValueError('Incorrect straddle flag')
    groups = [(0, 0), (0, 1)] + [(i, 0) for i in range(1, 8)]
    mask = 0
    for i, j in EDGES[1:]:
        (a, x), (b, _) = groups[i], groups[j]
        role, bit = divmod(tags[a, b], 2)
        mask |= (bit ^ (x if role == 1 else 0)) << (j * (j - 1) // 2 + i)
    return mask


def verify(records, masks, epsilon):
    expected = set(range(1024)) - {0, 46, 165, 217, 717, 972, 1023}
    worst = Fraction()
    minimum_margin = None
    for label, shape, word, axes, weights in records:
        if label not in expected:
            raise ValueError('Unknown or repeated primary cell')
        expected.remove(label)
        if len(axes) != 8 or any(len(v) != 3 or any(type(x) is not int for x in v) for v in axes):
            raise ValueError('Invalid integer direction tuple')
        determinants = [dot(axes[i], cross(axes[j], axes[k])) for i, j, k in TRIPLES]
        if 0 in determinants or word != sum((d < 0) << k for k, d in enumerate(determinants)):
            raise ValueError('Direction tuple has the wrong determinant order')
        mask = expand(shape)
        if not any(isomorphic(eulerian(mask | internal), masks[label] ^ reflection)
                   for internal in (0, 1) for reflection in (0, ALL_EDGES)):
            raise ValueError('Grouping belongs to a different primary label')
        if any(e == 0 for e, _ in weights):
            raise ValueError('A parallel edge has no cross-product normal')
        score, margin = bounds([axes[0], *axes], mask, weights)
        if score >= Fraction(15199, 20000) or margin <= 2 * epsilon + epsilon**2:
            raise ValueError(f'Insufficient projective margin for {label}')
        worst = max(worst, score)
        minimum_margin = margin if minimum_margin is None else min(margin, minimum_margin)
    if expected:
        raise ValueError(f'Missing {len(expected)} primary labels')
    print(f'Verified 1017 one-pair direction families, largest clearance bound {float(worst):.10f}, '
          f'minimum normalized perturbation margin {float(minimum_margin):.10g}.')


if __name__ == '__main__':
    root = HERE.parents[1]
    with TemporaryDirectory() as directory:
        binary = Path(directory) / 'masks'
        subprocess.run(['c++', '-O2', '-std=c++17', root/'checkpoint/enumerate_chiralities.cpp',
                        '-o', binary], check=True)
        masks = list(map(int, subprocess.check_output([binary, '--up-to-reflection']).splitlines()))
    if len(masks) != 1024 or len(set(masks)) != 1024:
        raise ValueError('Incorrect primary mask enumeration')
    with gzip.open(HERE/'one-pair-projective.json.gz', 'rt') as stream:
        verify(json.load(stream), masks, Fraction(1, 12800))
