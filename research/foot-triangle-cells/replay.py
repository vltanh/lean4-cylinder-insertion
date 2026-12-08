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


def angular(record, root, tetrahedron, coupled):
    shape, word, method, *arguments = record
    if method == 'coupled-faces':
        if len(arguments) != 1 or type(arguments[0]) is not int or not 0 < arguments[0] <= 100000000 or coupled is None:
            raise ValueError('Invalid coupled-face record')
        subprocess.run([str(coupled), shape, str(word), str(arguments[0])], check=True)
        return
    if method == 'tetrahedron':
        if word != 5 or tetrahedron is None:
            raise ValueError('A four-face certificate requires positive cofactor orientation')
        subprocess.run([str(tetrahedron), shape, '2000000000'], check=True)
        return
    if method in ('additional-restriction', 'one-restriction'):
        folder = 'one-doublet-cells' if method == 'one-restriction' else 'additional-doublet-cells'
        source = root/'research'/folder
        sys.path.insert(0, str(source))
        verifier = load_file('transferred_pair_' + method.replace('-', '_'), source/'replay.py')
        record = [shape, word, *arguments]
        if method == 'one-restriction':
            verifier.check_record(record, root)
        else:
            verifier.verify_record(record, root)
        return
    if method == 'wide-kernel':
        source = root/'research/wide-doublet-cells'
        sys.path.insert(0, str(source))
        checker = load_file('wide_doublet_checker', source/'replay.py')
        checker.check_record([shape, word, 'new', *arguments], root)
        return
    if method == 'cap-geometry':
        from verify_cap_word import replay
        replay(root, shape, word, *arguments)
        return
    if method == 'old-foot':
        from verify_word import replay
        replay(root, shape, word, *arguments)
        return
    source = root/'research/reflected-doublet-cells'
    sys.path.insert(0, str(source))
    solver = load_file('reflection_checker', source/'replay.py')
    solver.angular(record, root)


def reconstructed(root, work, labels, homogeneous_eight=False):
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
    if homogeneous_eight:
        # Each parallel group can be twisted in either direction. A forbidden
        # homogeneous eight in any twist rules out the original grouping.
        homogeneous = build('homogeneous', root/'classification/homogeneous/grouped.cpp')
        grouped = subprocess.check_output([homogeneous, '3'], input=grouped)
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
    if record[2] == 'frontier':
        from verify_cap_word import replay
        replay(root, *record[:2], *record[3:])
    else:
        from verify_word import replay
        replay(root, *record)
    return tuple(record[:2])


def check(root, workers, archive):
    data = json.loads((HERE/archive).read_text())
    targets = list(map(int, data['residual']))
    assert len(set(targets)) == len(targets) and all(0 <= n < 1024 for n in targets)
    sys.path.insert(0, str(root/'research/three-doublet-transfer'))
    from restrictions import proves
    records = data['kernels']
    with TemporaryDirectory() as directory:
        tetrahedron = None
        if any(r[2] == 'tetrahedron' for r in records):
            tetrahedron = Path(directory)/'four-faces'
            subprocess.run(['c++', '-O3', '-std=c++17', '-fsanitize=undefined',
                            '-fno-sanitize-recover=all', str(root/'research/four-direction-cells/check.cpp'),
                            '-o', str(tetrahedron)], check=True)
        coupled = None
        if any(r[2] == 'coupled-faces' for r in records):
            coupled = Path(directory)/'coupled-faces'
            subprocess.run(['c++', '-O3', '-std=c++17', '-fsanitize=undefined',
                            '-fno-sanitize-recover=all', str(root/'research/coupled-direction-cells/check.cpp'),
                            '-o', str(coupled)], check=True)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            list(pool.map(partial(angular, root=root, tetrahedron=tetrahedron, coupled=coupled), records))
    proven = set()
    for shape, rows in data['restrictions'].items():
        for word, mask, v, k in rows:
            assert 0 <= v < len(data['variants']) and 0 <= k < len(records)
            assert proves(shape, word, mask, data['variants'][v], *records[k][:2])
            proven.add((shape, word))
    with TemporaryDirectory() as tmp:
        projected = reconstructed(root, Path(tmp), targets, data.get('homogeneous_eight', False))
    all_words = set.union(*projected.values())
    assert proven <= all_words
    if data.get('cyclic'):
        cycle = load_file('cycle_checker', root/'research/cyclic-doublets/replay.py')
        cycle.check(workers)
        excluded_shapes = {shape for shape, _ in all_words if cycle.cyclic_shape(shape)}
        cyclic_words = {key for key in all_words if key[0] in excluded_shapes}
        print(f'{len(cyclic_words)} projected words excluded by cyclic straddling.', flush=True)
        proven.update(cyclic_words)
    for label in targets:
        residual = sorted(projected[label] - proven)
        assert residual == sorted(map(tuple, data['residual'][str(label)])), (label, residual)
        print(f'{label}: {len(projected[label])} projected, {len(residual)} remaining', flush=True)
    print(f'{len(records)} geometric kernels verified.', flush=True)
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
    parser.add_argument('--archive', choices=('certificates.json', 'cap-certificates.json'),
                        default='certificates.json')
    args = parser.parse_args()
    check(args.repository.resolve(), args.workers, args.archive)
