"""Replay the 2+3 exterior split with either two normalized pairs or one incoming pair."""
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
EXTENSION = RESEARCH / 'three-pair-order-extension'
spec = importlib.util.spec_from_file_location('three_pair_order_extension', EXTENSION / 'replay.py')
cover = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cover)
from check_two_incoming import sine_table, vertices


@cache
def layouts(shape):
    kinds, edges = cover.parse(shape)
    singletons = {i for i, kind in enumerate(kinds) if kind == '3'}
    pairs = set(range(len(kinds))) - singletons
    if len(singletons) != 3 or len(pairs) != 3:
        return ()
    enclosed = {pivot: set() for pivot in pairs}
    for (i, j), (outer, _) in edges.items():
        if outer is not None:
            enclosed[outer].add(j if outer == i else i)
    cases = []
    for pivot in pairs:
        if len(enclosed[pivot]) != 2 or not enclosed[pivot] <= singletons:
            continue
        a, b = pairs - {pivot}
        if not enclosed[a] and not enclosed[b]:
            cases.append((pivot, 'two normalized pairs'))
        for incoming, homogeneous in ((a, b), (b, a)):
            others = enclosed[incoming]
            if not enclosed[homogeneous] and pivot in others and others <= singletons | {pivot}:
                cases.append((pivot, 'one incoming pair'))
    return tuple(cases)


def reason(shape, word):
    splits = set(cover._sign_counts(shape, word))
    for pivot, name in layouts(shape):
        if (pivot, 2, 3) in splits:
            return name
    return None


def check_width_band(task):
    binary, band, mode = task
    boxes = list(vertices(band))
    rows = [sine_table(), str(len(boxes)), *[' '.join(map(str, row)) for row in boxes]]
    arguments = [str(binary), str(band), '2']
    if mode == 'incoming':
        arguments.append(mode)
    result = subprocess.run(arguments, input='\n'.join(rows)+'\n', text=True, capture_output=True, check=True)
    if result.stdout.strip() != 'excluded':
        raise ValueError(f'Unresolved {mode} band {band}')
    return f'{mode} {band}–{band+1} degrees: {result.stderr.strip()}'


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--part', choices=('all','coverage','width'), default='all')
    args = parser.parse_args()
    archive = json.loads((HERE / 'certificates.json').read_text())
    base = json.loads((cover.BASE / 'certificates.json').read_text())
    previous = json.loads((EXTENSION / 'certificates.json').read_text())
    known = set(map(tuple, base['kernels'] + previous['kernels']))
    if not set(map(tuple, archive['kernels'])) <= known:
        raise ValueError('Unverified kernel reference')
    if args.part in ('all', 'coverage'):
        cover.verify_coverage(archive, base, HERE, reason)
    if args.part in ('all', 'width'):
        with TemporaryDirectory() as temp:
            tasks = []
            for mode, source in [('normalized', 'homogeneous_layout.cpp'), ('incoming','wide_layout.cpp')]:
                binary = Path(temp)/mode
                subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                                RESEARCH/'straddled-outsiders'/source,'-o',binary], check=True)
                tasks.extend((binary, h, mode) for h in range(80,87))
            with ProcessPoolExecutor(args.workers) as pool:
                for result in pool.map(check_width_band,tasks):
                    print(result, flush=True)


if __name__ == '__main__':
    main()
