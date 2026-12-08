"""Replay complete two-doublet labels by six-direction geometric restrictions."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import importlib.util
from itertools import combinations
import json
from math import comb
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def setup(root):
    paths = [root/'research'/name for name in ('two-doublet-coverage',
             'foot-triangle-cells', 'three-doublets', 'direction-area',
             'three-doublet-hemispheres', 'reflected-doublet-cells',
             'three-doublet-transfer')]
    sys.path[:0] = [str(p) for p in paths]


def base_module(root):
    source = root/'research/two-doublet-coverage/replay.py'
    spec = importlib.util.spec_from_file_location('archived_two_doublets', source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check_record(record, root):
    shape, word, family, mode, seed = record
    types, tags = shape.split('-')
    n = len(types)
    if not (4 <= n <= 7 and len(tags) == comb(n, 2) and set(tags) <= set('012345')
            and set(types) <= set('0123') and type(word) is int and 0 <= word < 1 << comb(n, 3)
            and type(seed) is int and 0 <= seed < 2**31):
        raise ValueError('Invalid angular record')
    setup(root)
    if family == 'four':
        if word != 5 or mode != 'positive' or n != 4:
            raise ValueError('Invalid positive-circuit record')
        cpp = root/'research/four-direction-cells/check.cpp'
        with TemporaryDirectory() as work:
            exe = Path(work)/'positive_circuit'
            subprocess.run(['g++', '-std=c++17', '-O3', '-fsanitize=undefined',
                            '-fno-sanitize-recover=all', str(cpp), '-o', str(exe)], check=True)
            subprocess.run([str(exe), shape, '100000000'], check=True)
        return
    if family == 'base':
        base_module(root).check_kernel((shape, word, mode, seed))
        return
    if family != 'new' or mode not in ('O', 'ONB', 'XOW', 'XOGNW', 'XOWJ', 'XOFGNWJ', 'XOKMJNG', 'XOMGWJF'):
        raise ValueError('Unknown restriction')
    from enhanced import formula
    from extrema import constraints as contacts
    from side_order import comparisons
    from split_caps import split_constraints
    from wide_caps import constraints as intervals
    from z3replay import solve
    clauses = [split_constraints(shape)]
    if 'X' in mode:
        clauses.append(contacts(shape, word, seed, 2 if 'F' in mode else 4, 'J' in mode, 'M' in mode))
    if 'K' in mode:
        from safe_caps import constraints as safe_intervals
        clauses.extend([safe_intervals(shape, word, mode), comparisons(shape, word)])
    else:
        clauses.extend([intervals(shape, word, mode), comparisons(shape, word)])
    if 'N' in mode:
        from hemisphere import hemisphere
        clauses.append(hemisphere(n, word))
    if 'G' in mode:
        from sine_metric import constraints as sine
        clauses.append(sine(shape, word))
    source = formula(shape, word).replace('(check-sat)', '\n'.join(clauses)+'\n(check-sat)')
    result = solve(f'(set-option :smt.random_seed {seed})\n' + source)
    if result != 'unsat':
        raise ValueError(f'{shape} {word}: {result}')


def check(root, workers):
    source = root/'research/two-doublet-coverage'
    archive = json.loads((HERE/'certificates.json').read_text())
    records, targets = archive['records'], archive['targets']
    if len({tuple(r[:2]) for r in records}) != len(records) or len(set(targets)) != len(targets):
        raise ValueError('Repeated model or primary label')
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(partial(check_record, root=root), records))
    print(f'{len(records)} angular restrictions verified', flush=True)
    setup(root)
    from projections import surviving_orders
    with TemporaryDirectory() as directory:
        tmp = Path(directory)
        survivors = surviving_orders(root, targets, tmp, workers)
        counts = {str(i):len(rows) for i,rows in survivors.items()}
        if counts != archive['projection_counts']:
            raise ValueError(f'Projection mismatch: {counts}')
        with (tmp/'frames').open('w') as stream:
            for i,rows in survivors.items():
                for s,w in sorted(rows):
                    print(i,s,w,file=stream)
        (tmp/'kernels').write_text(''.join(f'{r[0]} {r[1]}\n' for r in records))
        subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined',
                        '-fno-sanitize-recover=all',str(source/'cover.cpp'),'-o',str(tmp/'cover')],check=True)
        result = subprocess.check_output([tmp/'cover',tmp/'kernels',tmp/'frames'],text=True)
        covered = {i:int(n)for row in result.splitlines()for i,n in [row.split()]}
        if covered != counts:
            raise ValueError(f'Coverage mismatch: {covered}')
    print('Complete two-doublet labels:', targets, counts, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository',type=Path,default=HERE.parents[1])
    parser.add_argument('--workers',type=int,default=1)
    args = parser.parse_args()
    check(args.repository.resolve(), args.workers)
