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


shared = load_checker('three-pair-shared-orders')
nested = load_checker('nested-three-pair-cells')
incoming = load_checker('three-straddled-incoming')
cover = shared.cover


def reason(shape, word):
    return (shared.negative.reason(shape, word) or incoming.reason(shape, word)
            or nested.nested_reason(shape, word))


def additional_references(archive):
    previous = json.loads((shared.HERE / 'certificates.json').read_text())
    known = set(map(tuple, previous['kernels']))
    return [ref for ref in shared.additional_references(archive) if tuple(ref) not in known]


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
        cover.verify_coverage(archive, base, HERE, reason)
    if args.part in ('all', 'kernels'):
        additional = additional_references(archive)
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(check_kernel, additional))
        print(f'Verified {len(additional)} additional kernel references', flush=True)


if __name__ == '__main__':
    main()
