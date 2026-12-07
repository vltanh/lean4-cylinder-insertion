"""Verify one-doublet groupings by exhaustive eight-direction determinants."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import importlib.util
import json
from math import comb
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def check_record(record, root):
    s, w, family, mode, seed = record
    wide = root/'research/wide-doublet-cells'
    sys.path.insert(0, str(wide))
    runner = module('wide_replay', wide/'replay.py')
    runner.setup(root)
    if family == 'base':
        runner.base_module(root).check_kernel((s,w,mode,seed))
        return
    if family == 'new' and mode == 'copies':
        if seed != 11:
            raise ValueError(record)
        from fixed_directions import formula as paired
        from z3replay import solve
        if solve('(set-option :smt.random_seed 11)\n' + paired(s,w)) != 'unsat':
            raise ValueError(record)
        return
    ty, tags = s.split('-')
    if (family != 'new' or mode not in ('XO','XOK','XOKMJ','XOGNW','XOFKJNG','XOKJ')
            or not 4 <= len(ty) <= 8 or len(tags) != comb(len(ty),2)
            or not 0 <= w < 1 << comb(len(ty),3) or not 0 <= seed < 1 << 31):
        raise ValueError(record)
    from enhanced import formula
    from extrema import constraints as contacts
    from hemisphere import hemisphere
    from safe_caps import constraints as safe_caps
    from side_order import comparisons
    from sine_metric import constraints as sine
    from split_caps import split_constraints
    from wide_caps import constraints as wide_caps
    from z3replay import solve
    clauses = [split_constraints(s),contacts(s,w,seed,2 if 'F' in mode else 4,
                                             'J' in mode,'M' in mode)]
    if 'K' in mode:
        clauses.append(safe_caps(s,w,mode))
    elif 'W' in mode:
        clauses.append(wide_caps(s,w,mode))
    clauses.append(comparisons(s,w))
    if 'N' in mode:
        clauses.append(hemisphere(len(ty),w))
    if 'G' in mode:
        clauses.append(sine(s,w))
    source = formula(s,w).replace('(check-sat)', '\n'.join(clauses)+'\n(check-sat)')
    if solve(f'(set-option :smt.random_seed {seed})\n'+source) != 'unsat':
        raise ValueError(record)


def compile_cpp(source, target, includes=()):
    flags = [option for p in includes for option in ('-I', str(p))]
    subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined',
                    '-fno-sanitize-recover=all',*flags,str(source),'-o',str(target)],check=True)
    return target


def projection_kernels(root, work):
    source = root/'research/three-doublets'
    two = root/'classification/geometry/two_pairs'
    three = root/'classification/geometry/three_pairs'
    caps = subprocess.check_output([sys.executable,source/'cap_table.py']).strip()
    if any((p/'cap_cos.h').read_bytes().strip() != caps for p in (two,three,source)):
        raise ValueError('Cosine table mismatch')
    (work/'fine_table.py').write_bytes((source/'fine_table.py').read_bytes())
    subprocess.run([sys.executable,work/'fine_table.py'],stdout=subprocess.DEVNULL,check=True)
    if json.loads((work/'fine_weights.json').read_text()) != json.loads((source/'fine_weights.json').read_text()):
        raise ValueError('Angular envelope mismatch')
    sys.path.insert(0,str(three))
    from lp_model import rows
    data = json.loads((HERE/'projections.json').read_text())
    bad = set()
    for shape, (full, terms) in data['farkas'].items():
        lhs,rhs,dim = rows(shape,bool(full))
        total = [0] * dim
        bound = 0
        for index, multiplier in terms:
            if not 0 <= index < len(rhs) or type(multiplier) != int or multiplier <= 0:
                raise ValueError((shape,index,multiplier))
            for col,coeff in lhs[index].items():
                total[col] += coeff * multiplier
            bound += rhs[index] * multiplier
        if any(total) or bound >= 0:
            raise ValueError(shape)
        bad.add(shape)
    if data['angle'] or data['weakened']:
        raise ValueError('Unexpected projection method')
    return bad



def replay(root, workers):
    data = json.loads((HERE/'certificates.json').read_text())
    records = data['records']
    if len(set((s,w)for s,w,*other in records)) != len(records):
        raise ValueError('Repeated restriction')
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(partial(check_record,root=root),records))
    print(f'{len(records)} one-doublet restrictions verified',flush=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        bad = projection_kernels(root,work)
        (work/'bad').write_text(''.join(s+'\n'for s in sorted(bad)))
        (work/'pool').write_text(''.join(f'{s} {w}\n'for s,w,*rest in records))
        exe = compile_cpp(root/'checkpoint/enumerate_chiralities.cpp',work/'labels')
        labels = subprocess.check_output([exe,'--up-to-reflection'],text=True).splitlines()
        target = data['label']
        if len(set(labels)) != 1024 or not 0 <= target < 1024:
            raise ValueError('Invalid primary class')
        two = root/'classification/geometry/two_pairs'
        exe = compile_cpp(HERE/'grouped.cpp',work/'grouped',(two,))
        group_data = subprocess.check_output([exe],text=True,input=f'{target} {labels[target]}\n')
        full_set = {line.split()[1] for line in group_data.splitlines()}
        expected = set(data['excluded_shapes'])
        if data['targets'] != [target] or len(full_set) != data['n_shapes'] or expected != full_set:
            raise ValueError('Grouping mismatch')
        (work/'groups').write_text(''.join(f'{target} {s}\n'for s in sorted(expected)))
        exe = compile_cpp(HERE/'orders.cpp',work/'orders',(two,root/'classification/geometry/doublet_splitters/angular46'))
        outputs = subprocess.check_output([exe,work/'pool',work/'bad',work/'groups'],text=True).splitlines()
        rows = [line.split() for line in outputs]
        if len(rows)!=len(expected) or {r[1] for r in rows}!=expected or any(len(r)!=4 or int(r[0])!=target or int(r[2])!=0 for r in rows):
            raise ValueError('Incomplete determinant cover')
        print(f'Class {target} has {len(expected)} excluded groupings out of {len(full_set)}.',flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository',type=Path,default=HERE.parents[1])
    p.add_argument('--workers',type=int,default=1)
    a = p.parse_args()
    replay(a.repository.resolve(),a.workers)
