"""Verify signed clearance bounds for neighborhoods of the integer direction tuples."""
import argparse
from itertools import combinations
from math import isqrt
from pathlib import Path
import json
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCALE = 10**12
EDGES = tuple(combinations(range(9), 2))


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def norm_bounds(squared):
    lower = isqrt(SCALE*SCALE*squared)
    return lower, lower + int(lower*lower != SCALE*SCALE*squared)


def evaluate(directions, mask, coefficients):
    if not coefficients or len(set(k for k,_ in coefficients)) != len(coefficients):
        raise ValueError('Empty or repeated support')
    loads = [[0,0,0] for _ in directions]
    denominator = uncertainty = 0
    for k, weight in coefficients:
        if type(k) is not int or not 0 <= k < 36 or type(weight) is not int or weight <= 0:
            raise ValueError('Invalid edge or multiplier')
        i, j = EDGES[k]
        u, v = directions[i], directions[j]
        normal = cross(u,v)
        sign = 1 - 2*((mask >> (j*(j-1)//2+i)) & 1)
        for h in range(3):
            value = sign*weight*normal[h]
            loads[i][h] += value
            loads[j][h] -= value
        denominator += weight*norm_bounds(dot(normal,normal))[0]
        uncertainty += weight*norm_bounds(dot(u,u)*dot(v,v))[1]
    numerator = sum(norm_bounds(dot(v,v))[1] for v in loads)
    return numerator, denominator, uncertainty


def check(source):
    rows = json.loads(source.read_text())
    poses = {}
    for row in rows:
        axes = row['directions']
        if len(axes) != 9 or any(len(v) != 3 or not any(v) or any(type(x) is not int for x in v)
                                  for v in axes):
            raise ValueError('Expected nine nonzero integer triples')
        for i in row['labels']:
            if i in poses:
                raise ValueError('Duplicate label')
            poses[i] = axes
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/'labels'
        subprocess.run(['c++','-O2','-std=c++17',ROOT/'checkpoint/enumerate_chiralities.cpp',
                        '-o',exe],check=True)
        masks = list(map(int,subprocess.check_output([exe,'--up-to-reflection']).splitlines()))
    if len(masks) != len(set(masks)) or len(masks) != 1024:
        raise ValueError('Unexpected chirality census')
    checked = set()
    for i, wide, center in json.loads((HERE/'direction-duals.json').read_text()):
        if i in checked or i not in poses:
            raise ValueError('Unexpected label')
        checked.add(i)
        num, den, size = evaluate(poses[i], masks[i], wide)
        # For independent unit-direction changes of chord at most 1/100,
        # perturb the numerator up by 4*size/100 and the denominator down by 2*size/100.
        if 4*(100*num+4*size) >= 3*(100*den-2*size):
            raise ValueError(f'Neighborhood bound failed at {i}')
        if center:
            num, den, _ = evaluate(poses[i], masks[i], center)
        if 125*num >= 74*den:
            raise ValueError(f'Center bound failed at {i}')
    if checked != set(poses) or len(checked) != 1018:
        raise ValueError('Incomplete direction catalogue')
    print(f'{len(checked)} centers below 74/125 and all chord-1/100 neighborhoods below 3/4.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path, nargs='?', default=HERE/'skew-directions.json')
    check(parser.parse_args().source)
