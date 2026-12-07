"""Exclude a complete closest-foot pose cube by a seven-outsider moment inequality."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from pair_bound import check
from potential import bernstein_charts, potential
from anchor_cells import cells, possible
from root_ledger import survives

HERE = Path(__file__).resolve().parent


def build(source, output, shared=False):
    flags = ['-shared','-fPIC'] if shared else []
    subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                    *flags,str(source),'-o',str(output)], check=True)


def replay(record_file, native, cover, scratch):
    data = json.loads(record_file.read_text())
    if 'reuse' in data:
        if set(data) != {'reuse','cube','depth'}:
            raise ValueError('A reused certificate may only supply a new grid cube')
        source = data['reuse']
        if not isinstance(source,str) or Path(source).name != source or not source.startswith('cube-'):
            raise ValueError('Expected a local original-cube certificate')
        original = json.loads((record_file.parent/source).read_text())
        if original.get('conditional') or 'reuse' in original:
            raise ValueError('Expected a full original-cube certificate')
        data = dict(original, cube=data['cube'], depth=data['depth'])
    blocks = json.loads((record_file.parent/data['kernel']).read_text())['blocks']
    cube = tuple(data['cube'])
    depth = data.get('depth', 3)
    if type(depth) is not int or not 3 <= depth <= 12:
        raise ValueError('Expected a closest-foot grid depth from 3 to 12')
    if len(cube) != 3 or any(type(x) is not int or not 0 <= x < 2**depth for x in cube):
        raise ValueError('Invalid closest-foot cube')
    for level in range(1, depth+1):
        ancestor = tuple(x >> (depth-level) for x in cube)
        if not possible(ancestor, 2**level):
            raise ValueError('Cube already excluded by pair geometry')
    cap = Fraction(data['closest_upper'])
    pair_cap = Fraction(data['pair_cap'])
    floor = Fraction(data['potential_floor'])
    weight = Fraction(data.get('anchor_weight','0'))
    reference = Fraction(data.get('anchor_reference','0'))
    if not 0 <= weight <= 1:
        raise ValueError('The anchor weight must lie in [0,1]')
    conditional = data.get('conditional', False)
    if type(conditional) is not bool:
        raise ValueError('Expected a boolean conditional flag')
    if conditional:
        print('Restricting to closest-foot dot at most',cap,flush=True)
    else:
        survives_cap, boxes = survives(cube,cap,22,depth)
        if survives_cap:
            raise ValueError('Could not certify closest-foot upper bound')
        print('Closest-foot upper bound:',cap,'in',boxes,'boxes',flush=True)
    check(blocks,cap,pair_cap,native)
    polynomial, order, denominator, error, norm = potential(blocks,data)
    total = (7+(42+98*weight)*pair_cap+49*weight**2
             -98*(1+weight)*floor+49*(1+weight)**2*norm)
    if total >= 0:
        raise ValueError('The squared norm upper bound must be negative')
    ceiling = Fraction(-((-total*10**9)//1),10**9)
    print('Squared norm bounded above by',ceiling,flush=True)
    extra = []
    if weight:
        chart, field = next(bernstein_charts(polynomial,order,denominator,reference+error))
        if chart != 0:
            raise ValueError('Anchor field must use the scalar quaternion chart')
        anchor_field = scratch/'anchor.bin'
        field.tofile(anchor_field)
        extra = [str(anchor_field),str(weight.numerator),str(weight.denominator)]
    if depth != 3:
        extra.extend(['--depth',str(depth)])
    outside_floor = floor-weight*reference
    for chart, field in bernstein_charts(polynomial,order,denominator,outside_floor+error):
        path = scratch/f'chart-{chart}.bin'
        field.tofile(path)
        subprocess.run([str(cover),str(path),str(chart),str(2*order+1),
                        *map(str,cube),str(cap.numerator),str(cap.denominator),*extra],check=True)
    if depth > 3:
        if conditional:
            raise ValueError('Fine-grid certificates must cover a complete cube')
        print('Excluded complete fine cube',cube,'at width',Fraction(1,2**depth),flush=True)
        return
    index = cells(3).index(cube)
    if conditional:
        print('Excluded cube',index,cube,'for closest-foot dot at most',cap,flush=True)
    else:
        print('Excluded complete original cube',index,cube,flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    parser.add_argument('--native', type=Path, help='Compiled bernstein_cover.cpp shared library')
    parser.add_argument('--cover', type=Path, help='Compiled anchored-moment/cover.cpp')
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        scratch = Path(directory)
        native = args.native.resolve() if args.native else scratch/'bernstein.so'
        cover = args.cover.resolve() if args.cover else scratch/'moment-cover'
        if not args.native:
            build(HERE.parent/'bernstein_cover.cpp',native,shared=True)
        if not args.cover:
            build(HERE/'cover.cpp',cover)
        replay(args.certificate.resolve(),native,cover,scratch)


if __name__ == '__main__':
    main()
