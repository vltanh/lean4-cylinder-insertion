"""Check primary order coverage and new angular certificates for labels 607 and 894."""
import argparse
import importlib.util
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
EXTENSION = RESEARCH / 'three-pair-order-extension'
spec = importlib.util.spec_from_file_location('order_extension', EXTENSION / 'replay.py')
extension = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extension)


def check_kernel(reference):
    extension.check_kernel(reference)


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--part', choices=('all', 'coverage', 'kernels'), default='all')
    parser.add_argument('--workers', type=int, default=1)
    options = parser.parse_args()
    base = json.loads((extension.BASE / 'certificates.json').read_text())
    archive = json.loads((HERE / 'certificates.json').read_text())
    if options.part in ('all', 'coverage'):
        extension.verify_coverage(archive, base, HERE)
    if options.part in ('all', 'kernels'):
        inherited = set(map(tuple, base['kernels']))
        for directory in (EXTENSION, RESEARCH / 'nested-three-pair-cells'):
            data = json.loads((directory / 'certificates.json').read_text())
            inherited.update(map(tuple, data['kernels']))
        additional = [row for row in archive['kernels'] if tuple(row) not in inherited]
        with ProcessPoolExecutor(options.workers) as pool:
            list(pool.map(check_kernel, additional))
        print(f'Verified {len(additional)} additional kernel references')


if __name__ == '__main__':
    main()
