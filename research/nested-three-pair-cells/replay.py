"""Replay determinant coverage and interval exclusions for three nested parallel pairs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import importlib.util
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
EXTENSION = HERE.parent / 'three-pair-order-extension'
spec = importlib.util.spec_from_file_location('order_extension', EXTENSION / 'replay.py')
extension = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extension)

from check_paired_orders import vertices as negative_exterior_vertices
from check_two_incoming import sine_table, vertices as both_exterior_vertices
from exterior_limit import _sign_counts
from restrictions import parse

# (singletons straddled by Y, singletons straddled by X, smaller exterior sign count at B).
CASES = ((3, 0, 1), (2, 0, 1), (2, 1, 0))


@cache
def nested_placements(shape):
    kinds, blocks = parse(shape)
    pairs = {i for i, kind in enumerate(kinds) if kind != '3'}
    singles = set(range(len(kinds))) - pairs
    if len(pairs) != 3 or len(singles) != 3:
        return ()
    enclosed = {i: set() for i in pairs}
    for (i, j), (outer, _) in blocks.items():
        if outer is not None:
            enclosed[outer].add(j if outer == i else i)
    options = []
    for b in pairs:
        if enclosed[b] != pairs - {b}:
            continue
        for x in pairs - {b}:
            y, = pairs - {b, x}
            if enclosed[x] & pairs == {y} and enclosed[y] <= singles:
                options.append((b, len(enclosed[y]), len(enclosed[x] & singles)))
    return tuple(options)


def nested_reason(shape, word):
    signs = set(_sign_counts(shape, word))
    for b, ny, nx in nested_placements(shape):
        for fy, fx, low in CASES:
            if (ny, nx) == (fy, fx) and (b, low, 3-low) in signs:
                return f'nested pairs ({ny}, {nx}, {low})'
    return None


def check_kernel(reference):
    extension.check_kernel(reference)


def check_band(task):
    binary, h, case = task
    vertices = both_exterior_vertices if h >= 76 else negative_exterior_vertices
    cover = list(vertices(h))
    data = '\n'.join([sine_table(), str(len(cover)), *[' '.join(map(str, row)) for row in cover]]) + '\n'
    result = subprocess.run([binary, str(h), *map(str, case)], input=data, capture_output=True, text=True, check=True)
    if result.stdout.strip() != 'excluded':
        raise ValueError((h, case, result.stdout))
    return f'{case} {h}–{h+1} degrees, {result.stderr.strip()}'


def main():
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--part', choices=('all', 'coverage', 'kernels', 'width'), default='all')
    options = parser.parse_args()
    archive = json.loads((HERE / 'certificates.json').read_text())
    base = json.loads((extension.BASE / 'certificates.json').read_text())
    if options.part in ('all', 'coverage'):
        extension.verify_coverage(archive, base, HERE, nested_reason)
    if options.part in ('all', 'kernels'):
        previous = json.loads((EXTENSION / 'certificates.json').read_text())
        known = set(map(tuple, base['kernels'] + previous['kernels']))
        additional = [ref for ref in archive['kernels'] if tuple(ref) not in known]
        with ProcessPoolExecutor(options.workers) as pool:
            list(pool.map(check_kernel, additional))
        print(f'{len(additional)} additional kernels verified', flush=True)
    if options.part in ('all', 'width'):
        with TemporaryDirectory() as tmp:
            binary = Path(tmp) / 'nested'
            subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined',
                            '-fno-sanitize-recover=all', HERE / 'nested.cpp', '-o', binary], check=True)
            jobs = [(binary, h, case) for case in CASES for h in range(76 if case[2] else 49, 90)]
            with ProcessPoolExecutor(options.workers) as pool:
                for result in pool.map(check_band, jobs):
                    print(result, flush=True)


if __name__ == '__main__':
    main()
