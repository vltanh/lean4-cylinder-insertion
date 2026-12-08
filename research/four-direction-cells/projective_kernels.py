"""Verify four-direction support-function certificates with integer edge weights."""
import argparse
from fractions import Fraction
from functools import cache
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'skew-direction-controls'))
from check_projective import cross, dot, primitive
sys.path.insert(0, str(HERE.parent / 'reflected-doublet-cells'))
from split_graph import sb

TARGET = Fraction(7653, 10000)
WIDTHS = (45, 99, 152)
PAIR_CAPS = (1848, 1300, 485)
BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1))
GROUP_EDGES = tuple(combinations(range(4), 2))


@cache
def constants():
    for width, bound in zip(WIDTHS, PAIR_CAPS):
        if 2000 * sb(Fraction(180 - width, 2))[1] > bound:
            raise ValueError('Invalid bound on the length of the sum of a parallel pair')
    if 4 - TARGET**2 > Fraction(1848, 1000)**2:
        raise ValueError('Invalid bound on the sum of two separated feet')


def check(shape, record):
    types, codes = shape.split('-')
    if (len(types) != 4 or not set(types) <= set('0123') or len(codes) != 6
            or not set(codes) <= set('012345')):
        raise ValueError(f'Invalid four-direction shape {shape}')
    groups = [(i, member) for i, typ in enumerate(types) for member in range(1 + (typ != '3'))]
    roles = dict(zip(GROUP_EDGES, map(int, codes)))
    for edge, code in roles.items():
        if code // 2 and types[edge[code // 2 - 1]] == '3':
            raise ValueError('A singleton cannot straddle another group')
    edges = [(p, q) for p, q in combinations(range(len(groups)), 2) if groups[p][0] != groups[q][0]]
    vectors = [[0, 0, 0] for _ in groups]
    support = {}
    for index, weight in record['cross']:
        if (type(index) != int or not 0 <= index < len(edges) or index in support
                or type(weight) != int or weight <= 0):
            raise ValueError('Invalid edge weight')
        p, q = edges[index]
        (a, x), (b, y) = groups[p], groups[q]
        role, bit = divmod(roles[a, b], 2)
        sign = 1 - 2 * (bit ^ ((role == 1 and x == 1) or (role == 2 and y == 1)))
        normal = cross(BASIS[a], BASIS[b])
        scaled = tuple(weight * v for v in normal)
        support[index] = scaled
        for axis in range(3):
            vectors[p][axis] += sign * scaled[axis]
            vectors[q][axis] -= sign * scaled[axis]

    pair_terms = []
    for vertices, value in record['loads']:
        p, q = vertices
        if (type(p) != int or type(q) != int or not 0 <= p < q < len(groups)
                or len(value) != 3 or any(type(v) != int for v in value)):
            raise ValueError('Invalid pair of feet or vector')
        a, b = groups[p][0], groups[q][0]
        cap = PAIR_CAPS[int(types[a])] if a == b else 1848
        pair_terms.append((cap, value))
        for axis in range(3):
            vectors[p][axis] -= value[axis]
            vectors[q][axis] -= value[axis]

    normals = {primitive(n) for n in support.values()}
    rays = {r for n, m in combinations(normals, 2) if (r := primitive(cross(n, m)))}
    if not rays:
        raise ValueError('Insufficient dual support')
    maximum = Fraction()
    for t in rays:
        denominator = sum(abs(dot(t, n)) for n in support.values())
        if denominator == 0:
            raise ValueError('Supported normals lie in a plane')
        numerator = 1000 * sum(abs(dot(t, b)) for b in vectors)
        numerator += sum(cap * abs(dot(t, z)) for cap, z in pair_terms)
        maximum = max(maximum, Fraction(numerator, 1000 * denominator))
    if maximum >= TARGET:
        raise ValueError(f'{shape} has an insufficient bound of {maximum}')
    return maximum


def verify(path=None):
    constants()
    records = json.loads((path or HERE / 'projective-kernels.json').read_text())
    seen = set()
    for shape, record in records:
        if shape in seen:
            raise ValueError('Duplicate pattern')
        check(shape, record)
        seen.add(shape)
    return seen


@cache
def archive():
    records = json.loads((HERE / 'projective-kernels.json').read_text())
    table = dict(records)
    if len(table) != len(records):
        raise ValueError('Duplicate projective pattern')
    return table


@cache
def verify_shape(shape):
    """Return the exact ratio for one archived positive-circuit signature."""
    constants()
    return check(shape, archive()[shape])


def universe():
    from restrictions import canonical
    patterns = set()
    for types in ('3333', '0333', '1333', '2333', '0033', '0133', '0233', '1133', '1233', '2233'):
        choices = [[str(v) for v in range(6) if v < 2 or types[pair[v // 2 - 1]] != '3']
                   for pair in GROUP_EDGES]
        for digits in product(*choices):
            patterns.add(canonical(types + '-' + ''.join(digits)))
    return patterns


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--census', action='store_true')
    args = parser.parse_args()
    checked = verify()
    print('Verified', len(checked), 'projective four-direction exclusions.')
    if args.census:
        patterns = universe()
        if len(patterns) != 1461 or not checked <= patterns:
            raise ValueError('The certificate does not match the four-direction universe')
        print('Enumerated', len(patterns), 'canonical patterns.')
