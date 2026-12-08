"""Verify the three-parallel-pair primary cells 723 and 1021."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
PREVIOUS = RESEARCH / 'negative-exterior-pairs'
spec = importlib.util.spec_from_file_location('negative_exterior_pairs', PREVIOUS / 'replay.py')
negative = importlib.util.module_from_spec(spec)
spec.loader.exec_module(negative)
cover = negative.cover


def additional_references(archive):
    inherited = set()
    for directory in (cover.BASE, RESEARCH / 'three-pair-order-extension',
                      RESEARCH / 'exterior-two-singletons', PREVIOUS,
                      RESEARCH / 'three-straddled-incoming', RESEARCH / 'nested-three-pair-cells',
                      RESEARCH / 'three-pair-shared-orders', RESEARCH / 'homogeneous-three-pair-cells',
                      RESEARCH / 'three-pair-sign-5-506'):
        table = json.loads((directory / 'certificates.json').read_text())
        inherited.update(map(tuple, table['kernels']))
    return [row for row in archive['kernels'] if tuple(row) not in inherited]


def check_kernel(reference):
    cover.check_kernel(reference)


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=('all', 'coverage', 'kernels'), default='all')
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    archive = json.loads((HERE / 'certificates.json').read_text())
    base = json.loads((cover.BASE / 'certificates.json').read_text())
    if args.part in ('all', 'coverage'):
        cover.verify_coverage(archive, base, HERE, negative.reason)
    if args.part in ('all', 'kernels'):
        additional = additional_references(archive)
        with ProcessPoolExecutor(args.workers) as workers:
            list(workers.map(check_kernel, additional))
        print(f'Verified {len(additional)} additional kernel references', flush=True)


if __name__ == '__main__':
    main()
