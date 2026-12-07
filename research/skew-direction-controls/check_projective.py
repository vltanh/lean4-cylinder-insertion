"""Verify the signed clearance dual over invertible linear transformations of each direction tuple."""
import argparse
import gzip
import json
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
EDGES = tuple(combinations(range(9), 2))


def dot(x, y):
    return x[0]*y[0] + x[1]*y[1] + x[2]*y[2]


def cross(x, y):
    a,b,c = x
    d,e,f = y
    return b*f-c*e, c*d-a*f, a*e-b*d


def primitive(x):
    g = gcd(*x)
    if not g:
        return None
    if next(a for a in x if a) < 0:
        g = -g
    return tuple(a//g for a in x)


def upper_root(n):
    return 1+isqrt(n-1) if n else 0


def bounds(axes, mask, weights):
    if not weights or len({e for e,w in weights}) != len(weights):
        raise ValueError('Empty or duplicated dual support')
    normals = []
    loads = [[0,0,0] for _ in axes]
    size=0
    for e,w in weights:
        if type(e) is not int or not 0 <= e < len(EDGES) or type(w) is not int or w <= 0:
            raise ValueError('Invalid edge weight')
        i,j = EDGES[e]
        size += w*upper_root(dot(axes[i],axes[i])*dot(axes[j],axes[j]))
        normal = cross(axes[i],axes[j])
        sign = 1-2*((mask >> (j*(j-1)//2+i)) & 1)
        normals.append(tuple(w*x for x in normal))
        for k in range(3):
            loads[i][k] += sign*w*normal[k]
            loads[j][k] -= sign*w*normal[k]
    directions = {primitive(v) for v in normals}
    rays = {r for u,v in combinations(directions,2) if (r := primitive(cross(u,v))) is not None}
    if not rays:
        raise ValueError('Empty ray set')
    maximum = Fraction()
    margin = None
    for ray in rays:
        total = sum(abs(dot(n,ray)) for n in normals)
        if not total:
            raise ValueError('Normals do not span three dimensions')
        numerator = sum(abs(dot(b,ray)) for b in loads)
        maximum = max(maximum,Fraction(numerator,total))
        local = Fraction(7653*total-10000*numerator,27653*size*upper_root(dot(ray,ray)))
        margin = local if margin is None else min(margin,local)
    return maximum, margin


def verify(directory, repo):
    fields = json.loads((repo/'research/skew-direction-controls/skew-directions.json').read_text())
    orders = {}
    for record in fields:
        axes = record['directions']
        signed = record['convex_order']
        if (len(axes) != 9 or any(len(u) != 3 or any(type(x) is not int for x in u) for u in axes)
                or sorted(map(abs,signed)) != list(range(1,10))):
            raise ValueError('Invalid primary direction tuple')
        conic = [[s, s*j, s*j*j] for v in signed for j in [abs(v)-1] for s in [1 if v>0 else -1]]
        for label in record['labels']:
            for kind, vectors in [('random', axes),('conic', conic)]:
                if (label,kind) in orders:
                    raise ValueError('Duplicate direction tuple')
                orders[label,kind] = vectors
    with TemporaryDirectory() as temp:
        exe = Path(temp)/'masks'
        subprocess.run(['c++','-O2','-std=c++17',repo/'checkpoint/enumerate_chiralities.cpp','-o',exe],check=True)
        masks = list(map(int,subprocess.check_output([exe,'--up-to-reflection']).splitlines()))
    if len(masks)!=1024 or len(set(masks))!=1024:
        raise ValueError('Invalid primary mask census')
    with gzip.open(directory/'projective-weights.json.gz','rt') as stream:
        rows = json.load(stream)
    certified = set(range(1024))-{0,46,165,717,972,1023}
    if set(orders) != {(label,kind)for label in certified for kind in ('random','conic')}:
        raise ValueError('Unexpected labels')
    margins = {}
    worst = {k: (Fraction(),-1) for k in ('random','conic')}
    for label,kind,weights in rows:
        score,margin = bounds(orders.pop((label,kind)),masks[label],weights)
        bound = Fraction(729,1000) if kind == 'random' else Fraction(74,100)
        epsilon = Fraction(1,650000)
        if score >= bound or margin <= 2*epsilon + epsilon*epsilon:
            raise ValueError(f'Projective bound failed on {kind} tuple {label}')
        margins[kind] = min(margins.get(kind, (margin,label)), (margin,label))
        worst[kind] = max(worst[kind], (score,label))
    if orders or len(rows)!=2036:
        raise ValueError('Incomplete projective certificate')
    for kind,(score,label) in worst.items():
        print(f'{kind}: 1018 projective families, worst bound {float(score):.10f} at {label} ({score})')
        margin,label = margins[kind]
        print(f'{kind}: minimal normalized perturbation margin {float(margin):.10g} at {label} ({margin})')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository',type=Path,default=HERE.parents[1])
    verify(HERE,parser.parse_args().repository.resolve())
