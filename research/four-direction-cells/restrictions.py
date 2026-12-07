"""Transfer exact four-direction exclusions to grouped determinant words."""
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def canonical(shape):
    """Fix the positive four-direction circuit. Only endpoint swaps and total inversion remain."""
    types, digits = shape.split('-')
    edges = {}
    for (i, j), value in zip(combinations(range(4), 2), map(int, digits)):
        role, bit = divmod(value, 2)
        edges[i, j] = ((i if role == 1 else j) if role else None, bit)
    target = sorted(types)
    best = None
    for order in permutations(range(4)):
        if [types[i] for i in order] != target:
            continue
        rows = []
        for i, j in combinations(order, 2):
            outer, bit = edges[tuple(sorted((i, j)))]
            role = 0 if outer is None else (2 if outer == i else 4)
            rows.append((role, bit, outer))
        for switches in range(16):
            for invert in (0, 1):
                result = ''.join(str(role + (bit ^ invert ^ (0 if outer is None else
                                         switches >> outer & 1))) for role, bit, outer in rows)
                if best is None or result < best:
                    best = result
    return ''.join(target) + '-' + best


@lru_cache(None)
def local_types(shape, word):
    """Return the canonical positive-circuit restriction of every four-direction subset."""
    types, digits = shape.split('-')
    n = len(types)
    order = sorted(combinations(range(n), 3), key=lambda x: sum(1 << i for i in x))
    if not 4 <= n <= 9 or not 0 <= word < (1 << len(order)):
        raise ValueError('Invalid determinant word')
    if set(types) - set('0123') or set(digits) - set('012345') or len(digits) != n*(n-1)//2:
        raise ValueError('Invalid group shape')
    edges = dict(zip(combinations(range(n), 2), map(int, digits)))
    for (i, j), code in edges.items():
        if code // 2 and types[(i, j)[code // 2 - 1]] == '3':
            raise ValueError('A singleton cannot straddle two endpoints')
    result = set()
    for subset in combinations(range(n), 4):
        if all(types[i] != '3' for i in subset):
            continue
        flips = {}
        for position, i in enumerate(subset):
            other_three = tuple(j for j in subset if i != j)
            flips[i] = (position & 1) ^ ((word >> order.index(other_three)) & 1)
        raw = ''.join(str(edges[i, j] ^ flips[i] ^ flips[j]) for i, j in combinations(subset, 2))
        result.add(canonical(''.join(types[i] for i in subset) + '-' + raw))
    return frozenset(result)


def proves(shape, word, verified):
    """The caller supplies only the kernels returned by check_kernels."""
    return not local_types(shape, word).isdisjoint(verified)


def check_kernels(work, workers=1):
    data = json.loads((HERE / 'kernels.json').read_text())
    if len(set(data)) != len(data):
        raise ValueError('Repeated kernel')
    exe = Path(work) / 'four_direction_cells'
    subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined', '-fno-sanitize-recover=all',
                    str(HERE / 'check.cpp'), '-o', exe], check=True)
    def run(kernel):
        subprocess.run([exe, kernel, '100000000'], check=True)
        return kernel
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return frozenset(pool.map(run, data))


if __name__ == '__main__':
    import argparse
    from tempfile import TemporaryDirectory
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers', type=int, default=1)
    args = p.parse_args()
    with TemporaryDirectory() as work:
        print('Verified', len(check_kernels(work, args.workers)), 'four-direction kernels.')
