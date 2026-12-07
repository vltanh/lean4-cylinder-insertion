"""Exact triple tests for a two-point marginal in the degree-limit JSON format."""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError('Enable Python assertions')


@dataclass(frozen=True)
class Pair:
    dot: F
    endpoints: tuple
    weight: int


def read_pairs(file):
    data = json.loads(file.read_text())
    n = data['grid']
    assert isinstance(n, int) and n > 0

    def circle(i):
        return F(n*n-i*i, n*n+i*i), F(2*n*i, n*n+i*i)

    pairs = []
    for sign, i, j, k, weight in data['points']:
        assert sign in (-1, 1) and isinstance(weight, int) and weight > 0
        assert all(isinstance(v, int) and 0 <= v <= n for v in (i, j, k))
        x, s = circle(i)
        y, t = circle(j)
        x *= sign
        z = F(2*k-n, n)
        if abs(z) == 1:
            z *= F(999999, 1000000)
        c = x*y-z*s*t
        ends = {(abs(x*z*t+s*y), t*t*(1-z*z)),
                (abs(s*z*y+x*t), s*s*(1-z*z))}
        assert all(c*c + a*a + b == 1 for a,b in ends)
        pairs.append(Pair(c, tuple(sorted(ends)), weight))
    assert pairs
    return pairs


def antipodal(pairs):
    correlations = {p.dot for p in pairs}
    gap = min(abs(x+y) for x,y in product(correlations, repeat=2))
    radius = min(F(1,100), gap*F(49,100))
    width = min(F(6,1000), (gap-radius)*F(49,100))
    if gap == 0:
        print('The full set of foot dots has an opposite pair.')
        return
    assert 2*width+radius < gap and 2*radius < F(7653,10000)
    mass = sum(p.weight for p in pairs if 2*(1+p.dot) <= radius*radius)
    total = sum(p.weight for p in pairs)
    print(f'Near-antipodal radius {radius}, foot-dot band radius {width}: '
          f'marginal residual {7*F(mass,total)} (positive gives a violation).')


def triangle_free(pairs, radius, indices=None):
    selected = pairs if indices is None else [pairs[i] for i in indices]
    assert selected and radius > 0
    correlations = {p.dot for p in selected}
    tolerance = 7*radius
    for first, second in combinations_with_replacement(selected, 2):
        for (a,b), (d,e), sign in product(first.endpoints, second.endpoints, (-1, 1)):
            base = first.dot*second.dot + sign*a*d
            radicand = b*e
            for c in correlations:
                # Distance from c to both base ± sqrt(radicand) exceeds tolerance.
                v = abs(c-base)
                if not ((v > tolerance and (v-tolerance)**2 > radicand)
                         or (v+tolerance)**2 < radicand):
                    return False
    return True


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', nargs='?', type=Path,
                        default=Path(__file__).with_name('degree-limit.json'))
    parser.add_argument('--radius', type=F, default=F(3,10**7))
    parser.add_argument('--indices', type=int, nargs='+', help='zero-based subset of the input atoms')
    args = parser.parse_args()
    pairs = read_pairs(args.certificate)
    antipodal(pairs)
    indices = args.indices
    if indices is not None:
        assert len(indices)==len(set(indices)) and all(0 <= i < len(pairs) for i in indices)
    if not triangle_free(pairs, args.radius, indices):
        raise SystemExit('The requested triangle-free coordinate neighborhood is unverified.')
    total = sum(p.weight for p in pairs)
    mass = sum(pairs[i].weight for i in indices) if indices is not None else total
    print(f'Triangle-free coordinate radius {args.radius}: marked mass >= {F(mass,total)}, '
          f'nine-foot upper bound 5/9, certified excess >= {F(mass,total)-F(5,9)}.')
