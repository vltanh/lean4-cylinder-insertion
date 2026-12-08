"""Replay the exact three-doublet restrictions, then exhaust each selected label."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import partial
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError('Run the certificate checker with Python assertions enabled')

HERE = Path(__file__).resolve().parent

def angle_check(record, source):
    sys.path.insert(0, str(source))
    from enhanced import formula as enhanced
    from six_formula import formula as baseline
    from z3replay import solve
    from hemisphere import hemisphere
    from matching import matching

    _, shape, order, method = record
    if method not in {'baseline', 'enhanced', 'hemisphere', 'matching', 'area', 'split', 'metric', 'strict'}:
        raise ValueError(method)
    smt = (baseline if method == 'baseline' else enhanced)(shape, order)
    if method == 'hemisphere' and 'declare-fun' in smt:
        extra = hemisphere(len(shape.split('-')[0]), order)
        smt = smt.replace('(check-sat)', extra + '\n(check-sat)')
    if method == 'matching' and 'declare-fun' in smt:
        if sum(1 if t == '3' else 2 for t in shape.split('-')[0]) != 9: raise ValueError(shape)
        smt = smt.replace('(check-sat)', matching(shape) + '\n(check-sat)')
    if method == 'area' and 'declare-fun' in smt:
        sys.path.insert(0, str(source.parent / 'direction-area'))
        from hull_cuts import area_constraints
        smt = smt.replace('(check-sat)', area_constraints(shape, order) + '\n(check-sat)')
    if method in {'split','metric','strict'} and 'declare-fun' in smt:
        sys.path.insert(0, str(source.parent / 'direction-area'))
        from split_caps import split_constraints
        extra = split_constraints(shape)
        if method == 'metric':
            from sine_metric import constraints
            extra = constraints(shape,order) + '\n' + extra
        if method == 'strict':
            from strict_angles import strict
            extra = strict(shape, order) + '\n' + extra
        smt = smt.replace('(check-sat)', extra + '\n(check-sat)')
    if solve(smt) != 'unsat':
        raise ValueError(f'Angular record failed: {record}')
    return 1

def replay(root, workers):
    case = json.loads((HERE / 'certificates.json').read_text())
    groups = root / 'classification/geometry/three_pairs'
    source = root / 'research/three-doublets'
    hom = root / 'classification/homogeneous'
    enum = root / 'checkpoint/enumerate_chiralities.cpp'
    if not enum.exists():
        enum = root / 'classification/chirality/enumerate_chiralities.cpp'
    targets = set(case['targets'])
    if not targets or not all(type(b) is int and 0 <= b < 1024 for b in targets):
        raise ValueError('Invalid target labels')
    models = json.loads((groups / 'lp-models.json').read_text())
    sys.path.insert(0, str(groups))
    from lp_model import rows

    ids = set()
    for key, (full, terms) in case['farkas'].items():
        k = int(key)
        lhs, rhs, size = rows(models[k], bool(full))
        total = [0] * size
        bound = 0
        for i, weight in terms:
            if type(weight) is not int or weight <= 0 or not 0 <= i < len(rhs):
                raise ValueError(f'Invalid Farkas term in {k}')
            for j, v in lhs[i].items():
                total[j] += weight * v
            bound += weight * rhs[i]
        if any(total) or bound >= 0:
            raise ValueError(f'Farkas certificate failed: {k}')
        ids.add(k)
    angles = set()
    for k, g, d, method in case['angle']:
        if k is None:
            if len(g.split('-')[0]) != 6: raise ValueError(g)
            angles.add((g, d))
        else:
            if models[k] != g or len(g.split('-')[0]) != 4 or d != 5:
                raise ValueError((k, g, d))
            ids.add(k)
    with TemporaryDirectory() as work:
        td = Path(work)
        cap = subprocess.check_output([sys.executable, source / 'cap_table.py']).strip()
        for folder in (source, groups):
            if cap != (folder / 'cap_cos.h').read_bytes().strip():
                raise ValueError('Cosine table mismatch')
        (td / 'fine_table.py').write_bytes((source / 'fine_table.py').read_bytes())
        subprocess.run([sys.executable, td / 'fine_table.py'], check=True, stdout=subprocess.DEVNULL)
        if json.loads((td / 'fine_weights.json').read_text()) != json.loads((source / 'fine_weights.json').read_text()):
            raise ValueError('Facing-angle bounds mismatch')
        if workers==1:
            for record in case['angle']:angle_check(record,source)
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                list(pool.map(partial(angle_check, source=source),case['angle']))
        print(f"Verified {len(case['farkas'])} Farkas certificates and {len(case['angle'])} angular contradictions.",flush=True)

        def build(name, cpp, *flags):
            path = td / name
            subprocess.run(['g++', '-O3', '-std=c++17', '-fsanitize=undefined',
                            '-fno-sanitize-recover=undefined', *flags, str(cpp),
                            '-o', str(path)], check=True)
            return path
        raw = subprocess.check_output([build('classes',enum),'--up-to-reflection'],cwd=td)
        if len(raw.splitlines()) != 1024: raise ValueError('Incomplete sign census')
        masks = raw.splitlines()
        selected = b''.join(str(b).encode() + b' ' + masks[b] + b'\n' for b in sorted(targets))
        # The wrapper includes the original exhaustive grouping generator.
        grouping_binary = build('groupings',HERE/'groupings.cpp','-I',str(groups))
        data = subprocess.check_output([grouping_binary],input=selected,cwd=td).splitlines()
        with (td/'shape_forms.csv').open('wb') as out:
            subprocess.run([build('shapes',hom/'shapes_filtered.cpp')],input=b'\n'.join(data)+b'\n',cwd=td,stdout=out,check=True)
        with (td/'shape_forms.csv').open() as fp:
            form_rows = list(csv.reader(fp))
        if {int(label) for label, _ in form_rows} != targets:
            raise ValueError('A selected label is missing from the grouping enumeration')
        shape_count = len({shape for _, shape in form_rows})
        print(f'{len(data)-1} grouped masks produce {shape_count} distinct grouped sign patterns.', flush=True)
        (td/'lp-models.json').write_bytes((groups/'lp-models.json').read_bytes())
        (td/'ids.txt').write_text(''.join(f'{k}\n' for k in sorted(ids)))
        (td/'angular.csv').write_text(''.join(f'{g},{d}\n' for g,d in sorted(angles)))
        subprocess.run([build('coverage',groups/'decision_angle.cpp'),'ids.txt','angular.csv'],cwd=td,check=True,stdout=subprocess.DEVNULL)
        with (td/'three_pairs_final.csv').open() as fp:
            statuses = {int(r['branch']):int(r['222111']) for r in csv.DictReader(fp)}
        if set(statuses) != set(range(1024)) or any(statuses[b] != 0 for b in targets):
            raise ValueError('An asserted label still has an uncovered oriented grouping')
        print(f'{len(targets)} complete three-doublet labels excluded: {sorted(targets)}')

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository',type=Path,default=HERE.parent.parent)
    parser.add_argument('--workers',type=int,default=1)
    options=parser.parse_args()
    replay(options.repository.resolve(),options.workers)
