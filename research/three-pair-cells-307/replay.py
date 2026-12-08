"""Reconstruct three-pair orders and check their geometric exclusions."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent


def load_checker(directory):
    spec = importlib.util.spec_from_file_location(directory, RESEARCH / directory / 'replay.py')
    checker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(checker)
    return checker


mixed = load_checker('three-pair-mixed-orders')
cover = mixed.cover


def additional_references(archive):
    inherited = set()
    for name in (cover.BASE.name, 'three-pair-order-extension', 'exterior-two-singletons',
                 'negative-exterior-pairs', 'three-straddled-incoming', 'nested-three-pair-cells',
                 'three-pair-shared-orders', 'homogeneous-three-pair-cells', 'three-pair-sign-5-506',
                 'three-pair-cells-49-313', 'three-pair-sign-88-897', 'three-pair-sign-671-997'):
        table = json.loads((RESEARCH / name / 'certificates.json').read_text())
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
    if args.part in ('all', 'coverage'):
        base = json.loads((cover.BASE / 'certificates.json').read_text())
        cover.verify_coverage(archive, base, HERE, mixed.reason)
    if args.part in ('all', 'kernels'):
        additional = additional_references(archive)
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(check_kernel, additional))
        print(f'Verified {len(additional)} additional kernel references', flush=True)


if __name__ == '__main__':
    main()
