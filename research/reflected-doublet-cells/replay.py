"""Reconstruct the three-doublet cover and check its geometric subproblems."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import json
import subprocess
import sys

TRANSFER = Path(__file__).resolve().parent.parent / 'three-doublet-transfer'
sys.path.insert(0,str(TRANSFER))
from restrictions import parse, proves

HERE = Path(__file__).resolve().parent


def angular(record, root):
    prior = root / 'research/three-doublet-hemispheres'
    area = root / 'research/direction-area'
    sys.path[:0] = [str(root/'research/three-doublets'), str(prior),
                    str(area), str(root/'research/two-doublet-coverage')]
    from enhanced import formula
    from hemisphere import hemisphere
    from matching import matching
    from side_log import links
    from side_order import comparisons
    from sine_metric import constraints as metric
    from slots import blockers
    from split_caps import split_constraints
    from strict_angles import strict
    from z3replay import solve

    s, d, mode, seed = record
    types, _ = parse(s)
    n = len(types)
    if type(d) is not int or not 0 <= d < 1 << comb(n, 3) or type(seed) is not int or not 0 <= seed < 2**31:
        raise ValueError(record)
    if mode == 'base':
        if n != 6:
            raise ValueError(record)
        from six_formula import formula
        mode = ''
    if set(mode) - set('SOGLNTMBCURFPDHIJVWQAYZxfadku') or len(mode) != len(set(mode)):
        raise ValueError(record)
    if 'L' in mode and not {'O','G'} <= set(mode):
        raise ValueError(record)
    if set(mode) & set('MBCU') and (n != 6 or types.count('3') != 3):
        raise ValueError(record)
    smt = formula(s, d)
    if 'declare-fun' in smt:
        parts = {'S': lambda: split_constraints(s), 'O': lambda: comparisons(s,d),
                 'G': lambda: metric(s,d), 'L': lambda: links(s,d),
                 'N': lambda: hemisphere(n,d), 'T': lambda: strict(s,d),
                 'M': lambda: matching(s), 'B': lambda: blockers(s)}
        for code, level in [('I', 1), ('J', 2), ('V', 3), ('W', 4)]:
            if code in mode:
                from split_graph import constraints as split_graph
                parts[code] = lambda level=level: split_graph(s, level)
        if 'f' in mode:
            if len(types) != 6 or types.count('3') != 3 or not any(c in mode[:mode.index('f')] for c in 'IJVW'):
                raise ValueError('The spanning factor requires a nine-vertex split graph')
            from reflected_factor import constraints as factor
            parts['f'] = lambda: factor(s)
        if 'k' in mode:
            if 'O' not in mode or mode.index('O') > mode.index('k'):
                raise ValueError('The tight closest-pair bounds require side variables')
            from close533 import constraints as tight_pair
            parts['k'] = lambda: tight_pair(s,d)
        if 'u' in mode:
            if 'O' not in mode or mode.index('O') > mode.index('u'):
                raise ValueError('The global 0.54 bound requires side variables')
            from close533 import constraints as tight_pair
            parts['u'] = lambda: tight_pair(s,d,global_54=True)
        if 'd' in mode:
            from foot_metric import constraints as feet
            parts['d'] = lambda: feet(s,d,sides=False)
        if 'a' in mode:
            from arcs import constraints as arcs
            parts['a'] = lambda: arcs(s,d)
        if 'A' in mode:
            from centering import constraints as center
            parts['A'] = lambda: center(s)
        if 'x' in mode:
            from quant_center import constraints as quant_center
            parts['x'] = lambda: quant_center(s,d)
        if 'Y' in mode:
            from centering import constraints as center2
            parts['Y'] = lambda: center2(s, role_dependent=True)
        if 'Z' in mode:
            from side_angle import constraints as side_angle
            if 'O' not in mode or mode.index('O')>mode.index('Z'):
                raise ValueError('Side-angle bounds require side variables')
            parts['Z'] = lambda: side_angle(s,d)
        if 'Q' in mode:
            if 'O' not in mode or mode.index('O') > mode.index('Q'):
                raise ValueError('The joint foot-direction test requires side variables')
            from short_pair import constraints as short_pair
            parts['Q'] = lambda: short_pair(s,d)
        if 'H' in mode:
            if 'G' in mode:
                raise ValueError(record)
            from side_half import half
            parts['H'] = lambda: half(s,d)
        if 'D' in mode:
            if 'O' not in mode or mode.index('O') > mode.index('D'):
                raise ValueError(record)
            from side_cells import constraints as side_cells
            parts['D'] = lambda: side_cells(n,d)
        if 'P' in mode:
            if 'G' not in mode or mode.index('G') > mode.index('P'):
                raise ValueError(record)
            from pluecker_metric import constraints as pluecker
            parts['P'] = lambda: pluecker(n,d)
        if 'F' in mode:
            from four_conflicts import constraints as conflicts
            parts['F'] = lambda: conflicts(s)
        if 'R' in mode:
            from parallel_replacement import constraints as ring
            parts['R'] = lambda: ring(s,d)
        if 'U' in mode:
            from parallel_bisectors import blockers as bisectors
            parts['U'] = lambda: bisectors(s,d)
        if 'C' in mode:
            from circuit_projection import constraints
            parts['C'] = lambda: constraints(s,d)
        extra = '\n'.join(parts[key]() for key in mode)
        smt = smt.replace('(check-sat)', extra + '\n(check-sat)')
    if solve(f'(set-option :smt.random_seed {seed})\n' + smt) != 'unsat':
        raise ValueError(f'Angular kernel failed: {record}')


def check(root, workers):
    data = json.loads((HERE/'certificates.json').read_text())
    labels = data['targets']
    if not labels or len(set(labels)) != len(labels) or any(type(b) is not int or not 0 <= b < 1024 for b in labels):
        raise ValueError('Invalid primary labels')
    src = root/'research/three-doublets'
    three = root/'classification/geometry/three_pairs'
    grouped = root/'research/three-doublet-hemispheres'
    proj = json.loads((root/'research/three-doublet-transfer/certificates.json').read_text())['projections']
    if proj.get('weakened') or set(proj['farkas']) & set(proj['angle']):
        raise ValueError('Invalid projection archive')
    directory = json.loads((three/'lp-models.json').read_text())
    indices = {name:i for i,name in enumerate(directory)}

    sys.path.insert(0, str(three))
    from lp_model import rows
    for model, (full, terms) in proj['farkas'].items():
        if len(parse(model)[0]) not in (4,5):
            raise ValueError(model)
        lhs, rhs, nvar = rows(model, bool(full))
        total, bound = [0]*nvar, 0
        for i, w in terms:
            if type(i) is not int or type(w) is not int or not 0 <= i < len(rhs) or w <= 0:
                raise ValueError(model)
            bound += w*rhs[i]
            for j,v in lhs[i].items():
                total[j] += w*v
        if any(total) or bound >= 0:
            raise ValueError(f'Farkas certificate failed: {model}')
    projections = {'enhanced':'', 'hemisphere':'N','metric':'GS','SOGL':'SOGL','SOD':'SOD'}
    jobs = list(data['kernels'])
    for model, method in proj['angle'].items():
        if len(parse(model)[0]) != 4:
            raise ValueError(model)
        jobs.append([model,5,projections[method],0])
    direct = data['kernels']
    witnesses = defaultdict(set)
    for shape, records in data['restrictions'].items():
        for word, mask, v, k in records:
            if not 0 <= k < len(direct) or not 0 <= v < len(data['variants']):
                raise ValueError('Invalid restriction witness')
            name, image = direct[k][:2]
            if not proves(shape,word,mask,data['variants'][v],name,image):
                raise ValueError(f'Invalid restriction: {shape} {word}')
            witnesses[shape].add(word)

    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        cap = subprocess.check_output([sys.executable,src/'cap_table.py']).strip()
        if any(cap != (folder/'cap_cos.h').read_bytes().strip() for folder in (src,three)):
            raise ValueError('Transverse cosine enclosures changed')
        script = work/'fine_table.py'
        script.write_bytes((src/'fine_table.py').read_bytes())
        subprocess.run([sys.executable,script],check=True,stdout=subprocess.DEVNULL)
        if json.loads((work/'fine_weights.json').read_text()) != json.loads((src/'fine_weights.json').read_text()):
            raise ValueError('Weighted angle enclosures changed')
        if workers == 1:
            for job in jobs:
                angular(job,root)
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                list(pool.map(partial(angular,root=root),jobs))
        print(f"Checked {len(proj['farkas'])} Farkas and {len(jobs)} angular certificates.",flush=True)

        def build(name, code, *args):
            exe = work/name
            subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined',
                            '-fno-sanitize-recover=undefined',*args,str(code),'-o',str(exe)],check=True)
            return exe
        masks = subprocess.check_output([build('labels',root/'checkpoint/enumerate_chiralities.cpp'),
                                         '--up-to-reflection']).splitlines()
        if len(masks) != 1024 or len(set(masks)) != 1024:
            raise ValueError('Invalid primary chirality census')
        subset = b''.join(str(b).encode() + b' ' + masks[b] + b'\n' for b in labels)
        forms = subprocess.check_output([build('groups',grouped/'groupings.cpp','-I',str(three))],input=subset)
        with (work/'shape_forms.csv').open('wb') as out:
            subprocess.run([build('shapes',root/'classification/homogeneous/shapes_filtered.cpp')],
                           input=forms,stdout=out,cwd=work,check=True)
        with (work/'shape_forms.csv').open() as f:
            shape_rows = list(csv.reader(f))
        if {int(b) for b,_ in shape_rows} != set(labels):
            raise ValueError('A requested label is absent from the grouped forms')
        (work/'lp-models.json').write_bytes((three/'lp-models.json').read_bytes())
        (work/'ids.txt').write_text(''.join(f'{indices[name]}\n' for name in set(proj['farkas']) | set(proj['angle'])))
        with (work/'angles.csv').open('w') as out:
            for shape, words in witnesses.items():
                for word in sorted(words):
                    print(shape,word,sep=',',file=out)
        subprocess.run([build('exhaust',three/'decision_angle.cpp'),'ids.txt','angles.csv'],
                       cwd=work,check=True,stdout=subprocess.DEVNULL)
        with (work/'three_pairs_final.csv').open() as f:
            result = {int(row['branch']):int(row['222111']) for row in csv.DictReader(f)}
        if set(result) != set(range(1024)) or any(result[b] for b in labels):
            raise ValueError('Incomplete primary-label cover')
        print(f"Checked {sum(map(len,witnesses.values()))} restrictions, {len(set(s for _,s in shape_rows))} grouped shapes and all 11,904 possible direction words.",flush=True)
        print(f'Excluded {len(labels)} complete three-doublet labels: {labels}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, default=HERE.parents[1])
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('workers must be positive')
    check(args.repository.resolve(), args.workers)
