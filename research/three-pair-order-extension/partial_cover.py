"""Replay a partial three-pair cover and report its unresolved primary orders."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import importlib.util
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
spec = importlib.util.spec_from_file_location('primary_checker', RESEARCH / 'three-pair-cells-670-1011' / 'replay.py')
checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checker)
sys.path.insert(0, str(RESEARCH / 'homogeneous-pair-cells'))
from branch_replay import assertions, solve, verify_fixed


def check_layouts(task):
    directory, record = task
    shape, word = record['shape'], record['word']
    checked, pending = record['verified'], record['open']
    layouts = checked + pending
    if not pending or len(set(map(tuple, layouts))) != len(layouts):
        raise ValueError(f'Invalid list of layouts for {word}')
    outside = assertions(shape, word, excluded_layouts=layouts)
    if solve('(set-logic QF_LRA)\n' + outside + '\n(check-sat)') != 'unsat':
        raise ValueError(f'Unlisted circular layout for {word}')
    for layout in checked:
        name = ''.join(map(str, layout))
        with gzip.open(directory / f'branch-{shape}-{word}-L{name}.json.gz', 'rt') as stream:
            data = json.load(stream)
        if (data['shape'], data['word'], data['layout']) != (shape, word, layout):
            raise ValueError(f'Layout certificate mismatch for {word}')
        verify_fixed(data)


def check_kernel(reference):
    checker.cover.check_kernel(reference)


def run(directory, expected_counts):
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    archive = json.loads((directory / 'certificates.json').read_text())
    labels = archive['primary_labels']
    pending = frozenset(('homogeneous-midpoint', r['shape'], r['word'])
                        for r in archive['remaining_layouts'])
    if len(pending) != len(archive['remaining_layouts']) or not pending.issubset(map(tuple, archive['kernels'])):
        raise ValueError('Invalid pending kernel references')
    archive['targets'] = labels
    base = json.loads((checker.cover.BASE / 'certificates.json').read_text())
    counts = checker.cover.verify_coverage(archive, base, directory, checker.mixed.reason, pending)
    if counts != expected_counts:
        raise ValueError(f'Unexpected primary census {counts}')
    additional = [r for r in checker.additional_references(archive) if tuple(r) not in pending]
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(check_kernel, additional))
        list(pool.map(check_layouts, [(directory, r) for r in archive['remaining_layouts']]))
    print(f'Verified {len(additional)} additional kernels; {len(pending)} canonical words remain open.')

