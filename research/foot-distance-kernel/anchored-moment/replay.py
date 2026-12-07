"""Exclude a complete closest-foot pose cube by a seven-outsider moment inequality."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from pair_bound import check
from potential import bernstein_charts, potential
from anchor_cells import cells
from root_ledger import survives

HERE = Path(__file__).resolve().parent


def build(source, output, shared=False):
    flags = ['-shared','-fPIC'] if shared else []
    subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                    *flags,str(source),'-o',str(output)], check=True)


def replay(record_file, native, cover, scratch):
    data = json.loads(record_file.read_text())
    blocks = json.loads((record_file.parent/data['kernel']).read_text())['blocks']
    cube = tuple(data['cube'])
    if cube not in cells(3):
        raise ValueError('Unknown original closest-foot cube')
    cap = Fraction(data['closest_upper'])
    pair_cap = Fraction(data['pair_cap'])
    floor = Fraction(data['potential_floor'])
    survives_cap, boxes = survives(cube,cap,22)
    if survives_cap:
        raise ValueError('Could not certify closest-foot upper bound')
    print('Closest-foot upper bound:',cap,'in',boxes,'boxes',flush=True)
    check(blocks,cap,pair_cap,native)
    polynomial, order, denominator, error, norm = potential(blocks,data)
    total = 7+42*pair_cap-98*floor+49*norm
    if total >= 0:
        raise ValueError('The squared norm upper bound must be negative')
    ceiling = Fraction(-((-total*10**9)//1),10**9)
    print('Squared norm bounded above by',ceiling,flush=True)
    for chart, field in bernstein_charts(polynomial,order,denominator,floor+error):
        path = scratch/f'chart-{chart}.bin'
        field.tofile(path)
        subprocess.run([str(cover),str(path),str(chart),str(2*order+1),
                        *map(str,cube),str(cap.numerator),str(cap.denominator)],check=True)
    print('Excluded complete original cube', cells(3).index(cube), cube, flush=True)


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
