"""Exhaust the two-doublet cells named in the certificate table."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from math import comb
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from projections import surviving_orders

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / 'research/three-doublets'
sys.path[:0] = [str(SOURCE), str(ROOT / 'research/direction-area'),
                str(ROOT / 'research/three-doublet-hemispheres')]


def check_kernel(record):
    from enhanced import formula
    from hemisphere import hemisphere
    from hull_cuts import area_constraints
    from half_side import constraints as half_side
    from matching import matching
    from pluecker_metric import constraints as pluecker
    from sector_split import split_sectors
    from side_order import comparisons
    from sine_metric import constraints as metric
    from split_caps import split_constraints
    from strict_angles import strict
    from z3replay import solve

    shape, word, options, seed = record
    types, codes = shape.split('-')
    n = len(types)
    if not (4 <= n <= 7 and set(types) <= set('0123') and
            len(codes) == comb(n, 2) and set(codes) <= set('012345') and
            type(word) is int and 0 <= word < 1 << comb(n, 3) and
            type(seed) is int and 0 <= seed < 2**31):
        raise ValueError(f'Invalid kernel {record}')
    if len(options) != len(set(options)) or set(options) - set('NSAMTOGPRCH'):
        raise ValueError(f'Invalid angular options {record}')
    if 'P' in options and ('G' not in options or options.index('G') > options.index('P')):
        raise ValueError(f'Grassmann–Plücker bounds require the shared determinant variables for {record}')
    if set(options) & set('AM') and (n != 7 or types.count('3') != 5):
        raise ValueError(f'Nine axes required for {record}')
    from five_singletons import SHAPE, WORD, verify
    if (shape, word, options) == (SHAPE, WORD, 'S'):
        verify()
        return
    smt = formula(shape, word, 0)
    if 'declare-fun' in smt:
        # Keep the recorded order of independent necessary inequalities.
        generators = {'N': lambda: hemisphere(n, word),
                      'S': lambda: split_constraints(shape),
                      'A': lambda: area_constraints(shape, word),
                      'M': lambda: matching(shape),
                      'T': lambda: strict(shape, word),
                      'O': lambda: comparisons(shape, word),
                      'G': lambda: metric(shape, word),
                      'P': lambda: pluecker(n, word),
                      'H': lambda: half_side(shape, word, 'G' in options)}
        if 'R' in options:
            from parallel_replacement import constraints as replacement
            generators['R'] = lambda: replacement(shape, word)
        extra = '\n'.join(generators[option]() for option in options if option != 'C')
        smt = smt.replace('(check-sat)', extra + '\n(check-sat)')
    smt = f'(set-option :smt.random_seed {seed})\n' + smt
    cases = split_sectors(smt) if 'C' in options and 'declare-fun' in smt else (smt,)
    for case in cases:
        if solve(case) != 'unsat':
            raise ValueError(f'Angular contradiction failed for {record}')


def replay(workers):
    archive = json.loads((HERE / 'certificates.json').read_text())
    targets, kernels = archive['targets'], archive['kernels']
    if not targets or len(targets) != len(set(targets)):
        raise ValueError('Invalid target collection')
    if not kernels or len(kernels) != len({(s, d) for s, d, _, _ in kernels}):
        raise ValueError('Invalid kernel collection')
    with TemporaryDirectory() as directory:
        work = Path(directory)
        if workers == 1:
            for record in kernels:
                check_kernel(record)
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                list(pool.map(check_kernel, kernels))
        print(f'Verified {len(kernels)} angular contradictions.', flush=True)
        candidates = surviving_orders(ROOT, targets, work, workers=workers)
        actual = {str(label): len(words) for label, words in candidates.items()}
        if actual != archive['projection_survivors']:
            raise ValueError(f'Projection counts changed: {actual}')
        checked = work / 'checked.txt'
        checked.write_text(''.join(f'{s} {d}\n' for s, d, _, _ in kernels))
        survivors = work / 'survivors.txt'
        with survivors.open('w') as f:
            for label in sorted(candidates):
                for shape, word in sorted(candidates[label]):
                    print(label, shape, word, file=f)
        binary = work / 'cover'
        subprocess.run(['g++', '-std=c++17', '-O3', '-fsanitize=undefined',
                        '-fno-sanitize-recover=undefined', str(HERE / 'cover.cpp'),
                        '-o', str(binary)], check=True)
        raw = subprocess.check_output([binary, checked, survivors], text=True)
        tally = {label: int(count) for label, count in
                 (line.split() for line in raw.splitlines())}
        if tally != actual:
            raise ValueError(f'Incomplete angular cover: {tally}')
        for label in sorted(candidates):
            print(f'Label {label}: all {actual[str(label)]} surviving orders excluded.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    replay(args.workers)
