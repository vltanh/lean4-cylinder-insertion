"""Verify the remaining orders of three-pair cell 1007 with six negative exterior feet."""
import argparse
from functools import cache
import importlib.util
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
PREVIOUS = RESEARCH / 'exterior-two-singletons'
spec = importlib.util.spec_from_file_location('exterior_two_singletons', PREVIOUS/'replay.py')
exterior = importlib.util.module_from_spec(spec)
spec.loader.exec_module(exterior)
cover = exterior.cover
from check_paired_orders import vertices


@cache
def pivots(shape):
    kinds, edges = cover.parse(shape)
    singles = {i for i, kind in enumerate(kinds) if kind == '3'}
    pairs = set(range(len(kinds))) - singles
    if len(pairs) != 3 or len(singles) != 3:
        return ()
    enclosed = {i: set() for i in pairs}
    for (i,j), (outer, _) in edges.items():
        if outer is not None:
            enclosed[outer].add(j if i == outer else i)
    result = []
    for pivot in pairs:
        if len(enclosed[pivot]) != 1 or not enclosed[pivot] <= singles:
            continue
        for wide in pairs - {pivot}:
            homogeneous, = pairs - {pivot,wide}
            if (not enclosed[homogeneous] and enclosed[wide] <= singles
                    and singles - enclosed[pivot] <= enclosed[wide]):
                result.append((pivot, wide))
    return tuple(result)


def reason(shape, word):
    previous = exterior.reason(shape, word)
    if previous is not None:
        return previous
    splits = set(cover._sign_counts(shape, word))
    if any((p,0,6) in splits for p,_ in pivots(shape)):
        return 'six negative exterior feet'
    return None


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=('coverage','geometry','all'), default='all')
    args = parser.parse_args()
    archive = json.loads((HERE/'certificates.json').read_text())
    base = json.loads((cover.BASE/'certificates.json').read_text())
    known = set(map(tuple,base['kernels']))
    for directory in (exterior.EXTENSION, PREVIOUS):
        known.update(map(tuple,json.loads((directory/'certificates.json').read_text())['kernels']))
    if not set(map(tuple,archive['kernels'])) <= known:
        raise ValueError('Unverified kernel reference')
    if args.part in ('coverage', 'all'):
        cover.verify_coverage(archive, base, HERE, reason)
    if args.part in ('geometry', 'all'):
        with TemporaryDirectory() as temp:
            binary = Path(temp)/'negative-exterior'
            subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                            RESEARCH/'three-straddled-incoming'/'check.cpp','-o',binary],check=True)
            boxes = list(vertices(49))
            rows = [exterior.sine_table(),str(len(boxes)),*[' '.join(map(str, row)) for row in boxes]]
            proc = subprocess.run([binary,'negative-exterior'],input='\n'.join(rows)+'\n',
                                  text=True,capture_output=True,check=True)
            if proc.stdout.strip() != 'excluded':
                raise ValueError('Unresolved negative exterior placement')
            print(f'Excluded at effective half-width 49 degrees: {proc.stderr.strip()}',flush=True)


if __name__ == '__main__':
    main()
