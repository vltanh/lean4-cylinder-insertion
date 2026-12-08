"""Reconstruct additional three-pair cells from the order cover and exact geometric exclusions."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
BASE = RESEARCH / 'order-cover'
sys.path.insert(0, str(RESEARCH / 'half-side-cells'))
import replay as order_cover
from check_paired_orders import excluded as paired_excluded
from exterior_limit import _sign_counts, impossible_upgraded as exterior_impossible, upgrade_exterior
from full_width import impossible_upgraded as width_impossible
from grouped_five import grouped_five
from incoming_orders import covered_words
from restrictions import parse, proves
from upgrade_width import upgrade


@cache
def two_straddled_pivots(shape):
    kinds, edges = parse(shape)
    singles = {i for i, kind in enumerate(kinds) if kind == '3'}
    pairs = set(range(len(kinds))) - singles
    if len(singles) != 3 or len(pairs) != 3:
        return ()
    enclosed = {pair: set() for pair in pairs}
    for (i, j), (outer, _) in edges.items():
        if outer is not None:
            enclosed[outer].add(j if i == outer else i)
    pivots = []
    for pivot in pairs:
        if len(enclosed[pivot]) != 2 or not enclosed[pivot] <= singles:
            continue
        for wide in pairs - {pivot}:
            homogeneous, = pairs - {pivot, wide}
            if not enclosed[homogeneous] and enclosed[wide] and enclosed[wide] <= singles:
                pivots.append(pivot)
    return tuple(pivots)


def geometric_reason(shape, word):
    if order_cover.module('cyclic-doublets').cyclic_shape(shape):
        return 'cyclic'
    stronger = upgrade_exterior(upgrade(shape, word), word)
    if (width_impossible(stronger) or grouped_five(shape) or exterior_impossible(stronger, word)
            or (shape, word) in covered_words() or (shape, word) in covered_words(mixed=True)
            or paired_excluded(shape, word)):
        return 'previous geometric exclusion'
    signs = set(_sign_counts(shape, word))
    if any((pivot, 2, 3) in signs for pivot in two_straddled_pivots(shape)):
        return 'two straddled singletons'
    return None


def kernel_key(reference):
    if reference[0] == 'homogeneous-midpoint':
        shape, word = reference[1:]
        return shape, word
    return order_cover.record_key(reference)


def check_kernel(reference):
    if reference[0] == 'homogeneous-midpoint':
        order_cover.module('homogeneous-pair-cells').verify_word(*reference[1:])
    else:
        # All additional inherited-checker leaves here use rational linear arithmetic.
        order_cover.check_leaf(('source', reference, None, None))


def read_rows(directory):
    with gzip.open(directory / 'restrictions.json.gz', 'rt') as stream:
        return json.load(stream)


def verify_coverage(archive, base_archive, directory=HERE, extra_reason=None, pending_kernels=frozenset()):
    labels = archive['targets']
    if labels != sorted(set(labels)) or any(type(i) is not int or i not in range(1024) for i in labels):
        raise ValueError('Invalid primary labels')
    with TemporaryDirectory() as work:
        frames = order_cover.module('foot-triangle-cells').reconstructed(
            RESEARCH.parent, Path(work), labels, homogeneous_eight=True)
    needed = set.union(*frames.values())
    reasons = {}
    for shape, rows in read_rows(BASE).items():
        for row in rows:
            key = shape, row[0]
            if key in needed:
                reasons[key] = 'order-cover restriction'
    for shape, word, _ in base_archive['terminal']:
        if (shape, word) in needed:
            reasons[shape, word] = 'order-cover terminal'
    kernels = archive['kernels']
    variants = archive['variants']
    for shape, rows in read_rows(directory).items():
        for word, mask, variant, index, *flag in rows:
            key = shape, word
            if key not in needed or key in reasons or flag not in ([], [True]):
                raise ValueError(f'Unexpected restriction: {key}')
            if not (0 <= variant < len(variants) and 0 <= index < len(kernels)):
                raise ValueError(f'Invalid indices: {key}')
            ref = kernels[index]
            # Midpoint normalization is proved for the original six-group
            # assignment with three homogeneous doublets and all nine feet.
            if ref[0] == 'homogeneous-midpoint':
                kinds, edges = parse(shape)
                if mask != 63 or kinds.count('0') != 3 or kinds.count('3') != 3 or any(
                        outer is not None for outer, _ in edges.values()):
                    raise ValueError(f'Invalid full homogeneous frame: {key}')
            source = upgrade_exterior(upgrade(shape, word), word) if flag else shape
            if not proves(source, word, mask, variants[variant], *kernel_key(ref)):
                raise ValueError(f'Invalid transfer: {key}')
            reasons[key] = 'pending kernel' if tuple(ref) in pending_kernels else 'additional restriction'
    for key in needed - reasons.keys():
        reason = geometric_reason(*key) or (extra_reason and extra_reason(*key))
        if not reason:
            raise ValueError(f'Unresolved order: {key}')
        reasons[key] = reason
    counts = {}
    for label, words in sorted(frames.items()):
        pending = sum(reasons[word] == 'pending kernel' for word in words)
        counts[label] = (len(words) - pending, pending)
        suffix = f', {pending} orders pending' if pending else ''
        print(f'{label}: {len(words) - pending} orders excluded{suffix}', flush=True)
    print(f'{len(needed)} distinct orders: {dict(Counter(reasons.values()))}', flush=True)
    return counts


def check_width_band(task):
    binary, band = task
    from check_two_incoming import sine_table, vertices
    cover = list(vertices(band))
    rows = [sine_table(), str(len(cover)), *[' '.join(map(str, vertex)) for vertex in cover]]
    result = subprocess.run([binary, str(band), '2'], input='\n'.join(rows)+'\n',
                            text=True, capture_output=True, check=True)
    if result.stdout.strip() != 'excluded':
        raise ValueError(f'Unresolved width band {band}')
    return f'{band}–{band + 1} degrees: {result.stderr.strip()}'


def main():
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--part', choices=('all', 'coverage', 'kernels', 'width'), default='all')
    args = parser.parse_args()
    archive = json.loads((HERE/'certificates.json').read_text())
    base = json.loads((BASE/'certificates.json').read_text())
    if args.part in ('all', 'kernels'):
        inherited = set(map(tuple, base['kernels']))
        new = [r for r in archive['kernels'] if tuple(r) not in inherited]
        with ProcessPoolExecutor(args.workers) as pool:
            list(pool.map(check_kernel, new))
        print(f'Verified {len(new)} additional kernel references', flush=True)
    if args.part in ('all', 'coverage'):
        verify_coverage(archive, base)
    if args.part in ('all', 'width'):
        with TemporaryDirectory() as directory:
            binary = Path(directory)/'wide-pair'
            subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined',
                            '-fno-sanitize-recover=all', RESEARCH/'straddled-outsiders'/'wide_layout.cpp',
                            '-o', binary], check=True)
            with ProcessPoolExecutor(args.workers) as pool:
                for result in pool.map(check_width_band, [(binary, band) for band in range(80, 87)]):
                    print(result, flush=True)


if __name__ == '__main__':
    main()
