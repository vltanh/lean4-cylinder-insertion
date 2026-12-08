"""Check the six-direction half-side certificates and reconstruct their primary cells."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RESEARCH = ROOT / 'research'
PATHS = ('three-doublets', 'two-doublet-coverage', 'direction-area', 'three-doublet-hemispheres',
         'reflected-doublet-cells', 'three-doublet-transfer', 'foot-triangle-cells', 'foot-triples',
         'additional-doublet-cells', 'one-doublet-cells', 'wide-doublet-cells')
sys.path[:0] = [str(RESEARCH / name) for name in PATHS]
sys.path.insert(0, str(RESEARCH / 'induced-cells'))
sys.path.insert(0, str(RESEARCH / 'straddled-outsiders'))
sys.path.append(str(RESEARCH / 'two-pair-refinement'))
from restrictions import proves
from half_side_words import formula
from z3replay import solve


@lru_cache(None)
def module(folder):
    spec = importlib.util.spec_from_file_location(folder.replace('-', '_') + '_checker',
                                                  RESEARCH / folder / 'replay.py')
    checker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checker)
    return checker


@lru_cache(None)
def source_table(path):
    return json.loads((ROOT / path).read_text())


def source_record(reference):
    if reference[0] == 'projective-four':
        if len(reference) != 3 or reference[2] != 5:
            raise ValueError(f'Invalid positive-circuit restriction {reference}')
        return 'four-direction-cells', 'projective', reference[1:]
    if reference[0] in ('face-interval', 'direct-cap'):
        if len(reference) < 4 or reference[3] not in ('tetrahedron', 'coupled-faces', 'cap-geometry'):
            raise ValueError(reference)
        return 'foot-triangle-cells', 'kernels', reference[1:]
    if reference[0] == "half-side":
        _, shape, word, method = reference
        return "half-side", "local", [shape, word, method]
    path, field, index = reference
    parent = Path(path).parent
    if parent.parent != Path('research') or parent.name not in PATHS + ('terminal-doublet-cells',):
        raise ValueError(reference)
    if Path(path).name not in ('certificates.json', 'cap-certificates.json', 'direct_certificates.json'):
        raise ValueError(reference)
    if field not in ('kernels', 'records', 'angle', 'terminal') or type(index) is not int or index < 0:
        raise ValueError(reference)
    return parent.name, field, source_table(path)[field][index]


def record_key(reference):
    _, field, record = source_record(reference)
    return tuple(record[1:3] if field == 'angle' else record[:2])


def check_leaf(task):
    if task[0] == 'word':
        shape, word, method = task[1]
        if solve(formula(shape, word, method)) != 'unsat':
            raise ValueError(f'Unresolved word {shape} {word} {method}')
        return
    _, reference, tetrahedron, coupled = task
    folder, field, record = source_record(reference)
    if field == 'projective':
        sys.path.insert(0, str(RESEARCH / 'four-direction-cells'))
        from projective_kernels import verify_shape
        verify_shape(record[0])
    elif folder == 'half-side':
        shape, word, method = record
        if solve(formula(shape, word, method)) != 'unsat':
            raise ValueError(f'Unresolved restriction {record}')
    elif folder in ('additional-doublet-cells', 'terminal-doublet-cells') and field == 'records':
        module('additional-doublet-cells').verify_record(record, ROOT)
    elif folder in ('wide-doublet-cells', 'one-doublet-cells') and field == 'records':
        module(folder).check_record(record, ROOT)
    elif folder == 'foot-triangle-cells' and field == 'kernels':
        module(folder).angular(record, ROOT, tetrahedron, coupled)
    elif folder == 'foot-triangle-cells' and field == 'terminal':
        module(folder).terminal_word(record, ROOT)
    elif folder == 'two-doublet-coverage' and field == 'kernels':
        module(folder).check_kernel(record)
    elif folder in ('reflected-doublet-cells', 'three-doublet-transfer') and field == 'kernels':
        module(folder).angular(record, ROOT)
    elif folder == 'three-doublet-hemispheres' and field == 'angle':
        module(folder).angle_check(record, RESEARCH/'three-doublets')
    else:
        raise ValueError(f'Unsupported source {reference}')


def verify_cover(archive, work, workers):
    labels = archive['targets']
    if labels != sorted(set(labels)) or not all(type(i) is int and 0 <= i < 1024 for i in labels):
        raise ValueError('Invalid primary labels')
    projected = module('foot-triangle-cells').reconstructed(ROOT, work, labels, homogeneous_eight=True)
    frames = set.union(*projected.values())
    cyclic = module('cyclic-doublets')
    cyclic.check(workers)
    cyclic_names = {s for s, _ in frames if cyclic.cyclic_shape(s)}
    needed = {(s, w) for s, w in frames if s not in cyclic_names}
    keys = list(map(record_key, archive['kernels']))
    variants = archive['variants']
    from upgrade_width import upgrade
    if archive.get('exterior_widths', False):
        if archive['exterior_widths'] is not True or not archive.get('exclude_six_exterior', False):
            raise ValueError('Invalid exterior width flag')
        from exterior_limit import upgrade_exterior
        ordinary_upgrade = upgrade
        def upgrade(shape, word):
            return upgrade_exterior(ordinary_upgrade(shape, word), word)
    for shape, rows in archive['restrictions'].items():
        for row in rows:
            word, mask, v, k, *flag = row
            if flag and (len(flag) != 1 or flag[0] is not True):
                raise ValueError('Invalid width upgrade flag')
            source = upgrade(shape, word) if flag else shape
            if not (0 <= k < len(keys) and 0 <= v < len(variants)):
                raise ValueError('Invalid restriction index')
            if not proves(source, word, mask, variants[v], *keys[k]):
                raise ValueError(f'Invalid geometric restriction on {shape} {word}')
            needed.remove((shape, word))
    for shape, word, method in archive['terminal']:
        needed.remove((shape, word))
    if archive.get('exclude_wide_homogeneous', False):
        if archive['exclude_wide_homogeneous'] is not True:
            raise ValueError('Invalid full-nine width flag')
        from full_width import impossible_upgraded
        subprocess.run([sys.executable, RESEARCH/'straddled-outsiders'/'check_outside_graph.py'], check=True)
        wide = {(s, w) for s, w in needed if impossible_upgraded(upgrade(s, w))}
        needed -= wide
        print(f'{len(wide)} projected words excluded by the full-nine width theorem.', flush=True)
    if archive.get('exclude_grouped_five', False):
        if archive['exclude_grouped_five'] is not True:
            raise ValueError('Invalid grouped-five flag')
        from grouped_five import grouped_five
        geometry = RESEARCH/'straddled-outsiders'/'check_grouped_five.py'
        subprocess.run([sys.executable, geometry, '--workers', str(workers)], check=True)
        excluded = {(shape, word) for shape, word in needed if grouped_five(shape)}
        needed -= excluded
        print(f'{len(excluded)} projected words excluded by the grouped-five theorem.', flush=True)
    if archive.get('exclude_six_exterior', False):
        if archive['exclude_six_exterior'] is not True:
            raise ValueError('Invalid six-exterior flag')
        from exterior_limit import impossible_upgraded as exterior_limit
        geometry = RESEARCH/'straddled-outsiders'/'check_exterior_capacity.py'
        subprocess.run([sys.executable, geometry, '--workers', str(workers)], check=True)
        excluded = {(s, w) for s, w in needed if exterior_limit(upgrade(s, w), w)}
        needed -= excluded
        print(f'{len(excluded)} projected words excluded by the six-exterior theorem.', flush=True)
    if archive.get('exclude_two_incoming', False):
        if archive['exclude_two_incoming'] is not True:
            raise ValueError('Invalid two-incoming flag')
        from incoming_orders import covered_words
        checker = RESEARCH/'straddled-outsiders'/'check_two_incoming.py'
        subprocess.run([sys.executable, checker, '--workers', str(workers)], check=True)
        excluded = needed & covered_words()
        needed -= excluded
        print(f'{len(excluded)} projected words excluded by the two-incoming interval proof.', flush=True)
    if archive.get('exclude_mixed_incoming', False):
        if archive['exclude_mixed_incoming'] is not True:
            raise ValueError('Invalid mixed incoming flag')
        from incoming_orders import covered_words
        checker = RESEARCH/'straddled-outsiders'/'check_two_incoming.py'
        subprocess.run([sys.executable, checker, '--mixed', '--workers', str(workers)], check=True)
        excluded = needed & covered_words(mixed=True)
        needed -= excluded
        print(f'{len(excluded)} projected words excluded by the mixed incoming interval proof.', flush=True)
    if archive.get('exclude_paired_orders', False):
        if archive['exclude_paired_orders'] is not True:
            raise ValueError('Invalid paired order flag')
        from check_paired_orders import excluded as paired_excluded
        checker = RESEARCH/'straddled-outsiders'/'check_paired_orders.py'
        subprocess.run([sys.executable, checker, '--workers', str(workers)], check=True)
        excluded = {key for key in needed if paired_excluded(*key)}
        needed -= excluded
        print(f'{len(excluded)} projected words excluded by the paired exterior interval proof.', flush=True)
    if needed:
        raise ValueError(f'{len(needed)} projected words remain')
    print(f'{len(frames)} distinct projected words covered across {len(labels)} primary cells.', flush=True)


def check(workers, directory=HERE):
    archive = json.loads((directory/'certificates.json').read_text())
    if archive.pop('restrictions_file') != 'restrictions.json.gz':
        raise ValueError('Invalid restriction archive path')
    with gzip.open(directory/'restrictions.json.gz', 'rt') as stream:
        archive['restrictions'] = json.load(stream)
    meridional = any(r[0] == 'half-side' and r[3] == 'meridional' for r in archive['kernels'])
    narrow_nine = (any(r[0] == 'half-side' and r[3] == 'narrow-nine' for r in archive['kernels'])
                   or any(row[2] == 'narrow-nine' for row in archive['terminal']))
    group_methods = {r[3] for r in archive['kernels'] if r[0] == 'half-side'}
    group_methods.update(row[2] for row in archive['terminal'])
    limited = {'limited-joint': 'pivot-joint', 'limited-spherical': 'pivot-spherical',
               'limited-turn': 'pivot-turn', 'limited-joint-174': 'pivot-joint',
               'limited-turn-174': 'pivot-turn'}
    if (group_methods.intersection(limited) or group_methods & {'three-pair-nested-exterior', 'three-pair-transport-hemisphere'}) and not archive.get('exclude_six_exterior', False):
        subprocess.run([sys.executable, RESEARCH/'straddled-outsiders'/'check_exterior_capacity.py',
                        '--workers', str(workers)], check=True)
    group_methods.update(limited[m] for m in limited if m in group_methods)
    if group_methods & {'transport-last-doublet', 'three-pair-transport-hemisphere'}:
        group_methods.add('pivot-joint')
    exterior = group_methods & {'pivot-joint', 'pivot-spherical', 'pivot-mirror', 'pivot-retained',
                                'strict-outside', 'narrow-nine-outside', 'pivot-turn', 'three-pair-nested-exterior'}
    if (narrow_nine or exterior) and not archive.get('exclude_wide_homogeneous', False):
        subprocess.run([sys.executable, RESEARCH/'straddled-outsiders'/'check_outside_graph.py'], check=True)
    joint_meridional = group_methods & {'pivot-joint', 'pivot-retained', 'pivot-turn'}
    if 'three-pair-ordered-span' in group_methods and not joint_meridional:
        subprocess.run([sys.executable, RESEARCH/'straddled-outsiders'/'check_span.py'], check=True)
    if joint_meridional:
        for checker in ('check_span.py', 'check_blocks.py'):
            subprocess.run([sys.executable, RESEARCH/'straddled-outsiders'/checker], check=True)
    if joint_meridional or meridional or group_methods & {'three-pair-ordered-span', 'three-pair-nested-exterior'} or any(row[2] == 'meridional' for row in archive['terminal']):
        subprocess.run([sys.executable, RESEARCH/'straddled-outsiders'/'check_capacity.py'], check=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        tetrahedron, coupled = work/'tetrahedron', work/'coupled'
        for src, exe in [('four-direction-cells', tetrahedron), ('coupled-direction-cells', coupled)]:
            subprocess.run(['c++','-O3','-std=c++17','-fsanitize=undefined',
                            '-fno-sanitize-recover=all', RESEARCH/src/'check.cpp','-o',exe], check=True)
        tasks = [('source', r, tetrahedron, coupled) for r in archive['kernels']]
        tasks.extend(('word', row) for row in archive['terminal'])
        with ProcessPoolExecutor(workers) as pool:
            for _ in pool.map(check_leaf, tasks):
                pass
        verify_cover(archive, work, workers)
    print('Completely excluded primary labels:', archive['targets'], flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    check(parser.parse_args().workers)
