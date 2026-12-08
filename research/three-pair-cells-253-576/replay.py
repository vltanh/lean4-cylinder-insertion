"""Reconstruct the primary orders and verify their geometric exclusions."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
source = HERE.parent / 'three-pair-cells-670-1011' / 'replay.py'
spec = importlib.util.spec_from_file_location('three_pair_checker', source)
checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checker)


def check_kernel(reference):
    checker.cover.check_kernel(reference)


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=('all', 'coverage', 'kernels'), default='all')
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    archive = json.loads((HERE / 'certificates.json').read_text())
    if args.part in ('all', 'coverage'):
        base = json.loads((checker.cover.BASE / 'certificates.json').read_text())
        checker.cover.verify_coverage(archive, base, HERE, checker.mixed.reason)
    if args.part in ('all', 'kernels'):
        additional = checker.additional_references(archive)
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(check_kernel, additional))
        print(f'Verified {len(additional)} additional kernel references', flush=True)


if __name__ == '__main__':
    main()
