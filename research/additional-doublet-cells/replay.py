"""Regenerate and cover the additional two-doublet sign classes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name,path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def verify_record(record, root):
    shape, word, family, mode, seed = record
    wide_path = root/'research/wide-doublet-cells'
    one_path = root/'research/one-doublet-cells'
    sys.path[:0] = [str(wide_path),str(one_path)]
    if family == 'coarse' and mode in ('angular','fine') and seed == 0:
        wide = load('wide_replay',wide_path/'replay.py')
        wide.setup(root)
        from z3replay import solve
        coarse = load('coarse_restriction',HERE/'coarse_angular.py')
        from enhanced import WEIGHTS as fine_weights
        weights = fine_weights if mode == 'fine' else coarse.WEIGHTS
        if solve(coarse.formula(shape,word,weights=weights)) != 'unsat':
            raise ValueError(record)
        return
    if family == 'new' and mode in ('XOKL','XOKY'):
        wide = load('wide_replay',wide_path/'replay.py')
        wide.setup(root)
        from enhanced import formula
        from extrema import constraints as contacts
        from safe_caps import constraints as safe_caps
        from side_order import comparisons
        from split_caps import split_constraints
        from z3replay import solve
        if mode == 'XOKL':
            restriction = load('homogeneous_pair',HERE/'homogeneous.py').constraints(shape)
        else:
            restriction = load('four_parallel_pairs',HERE/'four_pairs.py').constraints(shape,word)
        clauses = [split_constraints(shape),contacts(shape,word,seed,4),
                   safe_caps(shape,word,mode),restriction,comparisons(shape,word)]
        source = formula(shape,word).replace('(check-sat)','\n'.join(clauses)+'\n(check-sat)')
        if solve(f'(set-option :smt.random_seed {seed})\n'+source) != 'unsat':
            raise ValueError(record)
        return
    if family == 'new' and mode in ('XO','XOK','XOKMJ','copies','XOFKJNG','XOKJ'):
        one = load('one_replay',one_path/'replay.py')
        one.check_record(record,root)
        return
    wide = load('wide_replay',wide_path/'replay.py')
    wide.check_record(record,root)


def check(root, workers, certificate=None):
    source_file = HERE/'certificates.json' if certificate is None else Path(certificate)
    data = json.loads(source_file.read_text())
    records = data['records']
    labels = data['targets']
    if len({tuple(r[:2])for r in records})!=len(records) or len(set(labels))!=len(labels):
        raise ValueError('Repeated restriction or primary label')
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(partial(verify_record,root=root),records))
    print(f'{len(records)} angular restrictions verified',flush=True)
    source = root/'research/two-doublet-coverage'
    sys.path.insert(0,str(source))
    from projections import surviving_orders
    with TemporaryDirectory() as td:
        tmp = Path(td)
        rows = surviving_orders(root,labels,tmp,workers)
        counts = {str(b):len(v)for b,v in rows.items()}
        if counts != data['projection_counts']:
            raise ValueError(f'Projection mismatch: {counts}')
        (tmp/'frames').write_text(''.join(f'{b} {s} {w}\n'for b,v in rows.items() for s,w in sorted(v)))
        (tmp/'kernels').write_text(''.join(f'{r[0]} {r[1]}\n'for r in records))
        subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                        str(source/'cover.cpp'),'-o',str(tmp/'cover')],check=True)
        lines = subprocess.check_output([tmp/'cover',tmp/'kernels',tmp/'frames'],text=True).splitlines()
        actual = {b:int(c)for line in lines for b,c in [line.split()]}
        if actual!=counts:
            raise ValueError(f'Coverage mismatch: {actual}')
    print(f'Complete additional two-doublet labels: {labels} {counts}',flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository',type=Path,default=HERE.parents[1])
    p.add_argument('--workers',type=int,default=1)
    args = p.parse_args()
    check(args.repository.resolve(),args.workers)
