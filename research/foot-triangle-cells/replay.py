"""Reconstruct and verify complete three-doublet chirality exclusions."""
import argparse
import csv
import importlib.util
import json
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def load_file(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def angular(record, root):
    source = root/'research/reflected-doublet-cells'
    sys.path.insert(0, str(source))
    solver = load_file('reflection_checker', source/'replay.py')
    solver.angular(record, root)


def reconstructed(root, work, labels):
    research = root/'research'
    three = root/'classification/geometry/three_pairs'
    def build(name, source, *options):
        exe = work/name
        subprocess.run(['g++', '-O2', '-std=c++17', *options, str(source), '-o', str(exe)], check=True)
        return exe

    masks = subprocess.check_output([build('labels', root/'checkpoint/enumerate_chiralities.cpp'),
                                     '--up-to-reflection']).splitlines()
    assert len(set(masks)) == len(masks) == 1024
    selected = b''.join(f'{i} '.encode() + masks[i] + b'\n' for i in labels)
    groups = build('groups', research/'three-doublet-hemispheres/groupings.cpp', '-I', str(three))
    grouped = subprocess.check_output([groups], input=selected)
    shapes = build('shapes', root/'classification/homogeneous/shapes_filtered.cpp')
    path = work/'shape_forms.csv'
    with path.open('wb') as output:
        subprocess.run([shapes], input=grouped, cwd=work, stdout=output, check=True)
    forms = defaultdict(set)
    with path.open() as stream:
        for label, shape in csv.reader(stream):
            forms[int(label)].add(shape)
    assert set(forms) == set(labels)
    models = (three/'lp-models.json').read_bytes()
    (work/'lp-models.json').write_bytes(models)
    catalogue = json.loads(models)
    projections = json.loads((research/'three-doublet-transfer/certificates.json').read_text())['projections']
    assert not projections['weakened']
    excluded = set(projections['farkas']) | set(projections['angle'])
    assert excluded <= set(catalogue)
    (work/'ids').write_text(''.join(f'{i}\n' for i,s in enumerate(catalogue) if s in excluded))
    (work/'empty').touch()
    marker = 'status<<name'
    emit = 'if(ok){cout<<"FRAME "<<name;for(int k=0;k<mtx.tot;++k)if((possible[k/64]>>(k%64))&1)cout<<\' \'<<mtx.accepted[k];cout<<\'\\n\';}'
    source = (three/'decision_angle.cpp').read_text()
    if source.count(marker) != 1:
        raise ValueError('Unexpected determinant-census source')
    source = source.replace(marker, emit + marker)
    (work/'project.cpp').write_text(source)
    exe = build('project', work/'project.cpp', '-I', str(three))
    output = subprocess.check_output([exe, 'ids', 'empty'], cwd=work, text=True)
    projected = {}
    for line in output.splitlines():
        if line.startswith('FRAME '):
            _, shape, *words = line.split()
            assert shape not in projected
            projected[shape] = set(map(int, words))
    return {label: {(shape, w) for shape in names for w in projected.get(shape, ())}
            for label, names in forms.items()}


def terminal_word(record, root):
    from verify_word import replay
    replay(root, *record)
    return tuple(record[:2])


def check(root, workers):
    data = json.loads((HERE/'certificates.json').read_text())
    targets = list(map(int, data['residual']))
    assert len(set(targets)) == len(targets) and all(0 <= n < 1024 for n in targets)
    sys.path.insert(0, str(root/'research/three-doublet-transfer'))
    from restrictions import proves
    records = data['kernels']
    with ProcessPoolExecutor(max_workers=workers) as pool:
        list(pool.map(partial(angular, root=root), records))
    proven = set()
    for shape, rows in data['restrictions'].items():
        for word, mask, v, k in rows:
            assert 0 <= v < len(data['variants']) and 0 <= k < len(records)
            assert proves(shape, word, mask, data['variants'][v], *records[k][:2])
            proven.add((shape, word))
    with TemporaryDirectory() as tmp:
        projected = reconstructed(root, Path(tmp), targets)
    assert proven <= set.union(*projected.values())
    for label in targets:
        residual = sorted(projected[label] - proven)
        assert residual == sorted(map(tuple, data['residual'][str(label)])), (label, residual)
        print(f'{label}: {len(projected[label])} projected, {len(residual)} remaining', flush=True)
    print(f'{len(records)} exact angular kernels, {len(proven)} distinct restrictions verified.', flush=True)
    needed = set.union(*projected.values()) - proven
    terminal = data['terminal']
    keys = [tuple(record[:2]) for record in terminal]
    if len(set(keys)) != len(keys) or not set(keys) <= needed:
        raise ValueError('Repeated or unexpected terminal word')
    with ProcessPoolExecutor(max_workers=workers) as pool:
        proven.update(pool.map(partial(terminal_word, root=root), terminal))
    closed = sorted(i for i in projected if not projected[i] - proven)
    if closed != data['targets']:
        raise ValueError(f'Primary-label cover mismatch: {closed}')
    print('Completely excluded primary labels:', closed, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, default=HERE.parents[1])
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    check(args.repository.resolve(), args.workers)
