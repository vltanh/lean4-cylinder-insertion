"""Check three straddled singletons with a homogeneous pair and an incoming pair."""
import argparse
from concurrent.futures import ProcessPoolExecutor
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


@cache
def pivots(shape):
    kinds, edges = cover.parse(shape)
    singletons = {i for i, kind in enumerate(kinds) if kind == '3'}
    pairs = set(range(len(kinds))) - singletons
    if len(pairs) != 3 or len(singletons) != 3:
        return ()
    enclosed = {pivot: set() for pivot in pairs}
    for (i,j), (outer, _) in edges.items():
        if outer is not None:
            enclosed[outer].add(j if outer == i else i)
    result = []
    for pivot in pairs:
        if enclosed[pivot] != singletons:
            continue
        for incoming in pairs - {pivot}:
            homogeneous, = pairs - {pivot,incoming}
            if (not enclosed[homogeneous] and pivot in enclosed[incoming]
                    and enclosed[incoming] <= singletons | {pivot}):
                result.append(pivot)
    return tuple(result)


def reason(shape, word):
    previous = exterior.reason(shape, word)
    if previous is not None:
        return previous
    signs = set(cover._sign_counts(shape, word))
    if any((pivot,1,3) in signs for pivot in pivots(shape)):
        return 'three straddled singletons with one incoming pair'
    return None


def check_band(task):
    binary, band = task
    boxes = list(exterior.vertices(band))
    rows = [exterior.sine_table(), str(len(boxes)), *[' '.join(map(str, row)) for row in boxes]]
    proc = subprocess.run([binary, str(band)], input='\n'.join(rows)+'\n',
                          text=True, capture_output=True, check=True)
    if proc.stdout.strip() != 'excluded':
        raise ValueError(f'Unresolved incoming pair at half-width {band}')
    return f'{band}–{band+1}: {proc.stderr.strip()}'


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--part', choices=('coverage','width','all'), default='all')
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
    if args.part in ('width', 'all'):
        with TemporaryDirectory() as temp:
            binary = Path(temp)/'incoming'
            subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                            HERE/'check.cpp','-o',binary], check=True)
            with ProcessPoolExecutor(args.workers) as pool:
                for line in pool.map(check_band, [(binary,band) for band in range(76,87)]):
                    print(line,flush=True)


if __name__ == '__main__':
    main()
