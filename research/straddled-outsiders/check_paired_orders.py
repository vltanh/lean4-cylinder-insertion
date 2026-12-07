"""Replay signed six-direction orders with one or two homogeneous exterior pairs."""
import argparse
from bisect import bisect_right
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_two_incoming import GRID, SCALE, boxes, sine_table, upper_sine, vertices as mixed_vertices
from check_exterior_capacity import check as check_exterior_capacity
from check_outside_graph import check as check_outside
from exterior_limit import _sign_counts, counts

HERE = Path(__file__).resolve().parent
MIXED_ORDERS = {
    '012333-000002013023011': (21177,),
    '012333-000002003123000': (81412, 81668),
    '012333-000002023213000': (442975, 443007),
}
HOMOGENEOUS_ORDERS = {'001333-000000000223000': (227840,), '001333-000000000223100': (227328,)}

OPPOSITE_WIDE = {'011333-000000023213101': (33278,33279), '011333-000000023213111': (510,511)}
OPPOSITE_NORMALIZED = {'001333-000000111223011': (4278,4279)}


@lru_cache(None)
def negative_pivot(shape):
    from restrictions import parse
    kinds, edges = parse(shape)
    if len(kinds) != 6 or kinds.count('3') != 3:
        return None
    singles = {i for i, kind in enumerate(kinds) if kind == '3'}
    for pivot in range(6):
        straddled = {j if i == pivot else i for (i,j), (outer, _) in edges.items() if outer == pivot}
        if straddled == singles and all(outer in (None, pivot) for outer, _ in edges.values()):
            return pivot
    return None


def excluded(shape, word):
    if (shape, word) in covered_words():
        return True
    pivot = negative_pivot(shape)
    return pivot is not None and (pivot, 0, 4) in _sign_counts(shape, word)


def vertices(h):
    for box in boxes(h, 8, 18, 12):
        for branch in (-1, 1):
            yield (*box, branch, 0)
    keys = [-upper_sine(90*GRID-4*j) for j in range(721)]
    for left in range(-56, 56, 8):
        right = left+8
        minimum = max(0, left, -right)
        target = SCALE*7653//10000 - upper_sine((90-h-minimum)*GRID)
        if target > SCALE:
            continue
        limit = 4*min(720, bisect_right(keys, -target))
        for inclination in range(0, 180, 18):
            for phase in range(-90, 90, 12):
                lo, hi = max(-limit, phase*GRID), min(limit, (phase+12)*GRID)
                if lo <= hi:
                    yield ((left+90)*GRID, (right+90)*GRID, inclination*GRID, (inclination+18)*GRID,
                           -90*GRID+lo, -90*GRID+hi, 1, -1)


def check_band(task):
    binary, h, args = task
    if len(args) == 3 or args in (['--opposite-wide'], ['--opposite-normalized']):
        cover = list(mixed_vertices(h))
    else:
        cover = list(vertices(h))
    rows = [sine_table(), str(len(cover)), *[' '.join(map(str, vertex)) for vertex in cover]]
    result = subprocess.run([binary, str(h), *args], input='\n'.join(rows)+'\n',
                            text=True, capture_output=True, check=True)
    if result.stdout.strip() != 'excluded':
        raise ValueError(f'Unresolved exterior-pair order in band {h}: {args}')
    label = args[0] if args else 'two homogeneous pairs'
    return f'{label} {h}–{h+1} degrees, {result.stderr.strip()}'


@lru_cache(None)
def covered_words():
    from restrictions import transforms
    covered = set()
    for shape, words in {**MIXED_ORDERS, **HOMOGENEOUS_ORDERS, **OPPOSITE_WIDE, **OPPOSITE_NORMALIZED}.items():
        for positions, signs in transforms(shape, shape):
            reverse = (1 << len(positions))-1
            for word in words:
                equivalent = signs ^ sum(((word >> source) & 1) << target
                                         for target, source in enumerate(positions))
                covered.add((shape, equivalent))
                covered.add((shape, equivalent ^ reverse))
    return covered


def check(workers):
    sys.path.insert(0, str(HERE.parent/'three-doublets'))
    sys.path.insert(0, str(HERE.parent/'two-pair-refinement'))
    sys.path.insert(0, str(HERE.parent/'three-doublet-transfer'))
    from restrictions import triples, parse
    from itertools import combinations
    from nested_pivots import check_constant
    check_constant()
    check_outside(workers)
    check_exterior_capacity(workers)
    for shape in MIXED_ORDERS:
        kinds, digits = shape.split('-')
        assert kinds == '012333' and counts(shape)[0] == 0 and counts(shape)[2] == 2
        # A does not straddle or bracket B or P. B straddles P.
        assert int(digits[0]) // 2 == int(digits[1]) // 2 == 0
        assert int(digits[5]) // 2 == 1
        assert all(int(digits[i]) // 2 in (0, 1) for i in (9, 10, 11))
    for shape, words in HOMOGENEOUS_ORDERS.items():
        assert counts(shape)[:3] == (0, 0, 3)
        for word in words:
            assert set(_sign_counts(shape, word)) == {(2, 0, 4)}
    # Move the second pivot to the solver's third position and check the exact
    # determinant words and signed crossings hard-coded by --opposite-wide.
    permutation = (0,2,1,3,4,5)
    triple_order = triples(6)
    for shape, words in OPPOSITE_WIDE.items():
        assert counts(shape)[:3] == (0,2,2)
        _, edges = parse(shape)
        codes = []
        for i,j in combinations(permutation,2):
            outer, sign = edges[tuple(sorted((i,j)))]
            codes.append(str((2 if outer == i else 4 if outer == j else 0) + sign))
        assert ''.join(codes) in ('000000213023101', '000000213023111')
        for word in words:
            assert (1,2,3) in _sign_counts(shape, word)
            transformed = 0
            for bit, triple in enumerate(triple_order):
                group = [permutation[i] for i in triple]
                parity = sum(i>j for i,j in combinations(group,2)) % 2
                original = triple_order.index(tuple(sorted(group)))
                transformed |= (((word >> original) & 1) ^ parity) << bit
            assert transformed in (21175,21174,4791,4790)
    for shape, words in OPPOSITE_NORMALIZED.items():
        assert counts(shape)[:3] == (0,0,3)
        assert all((2,2,2) in _sign_counts(shape, word) for word in words)
    with TemporaryDirectory() as temp:
        binary = Path(temp)/'paired-order'
        subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined', '-fno-sanitize-recover=all',
                        HERE/'paired_order.cpp', '-o', binary], check=True)
        negative = Path(temp)/'negative-pairs'
        subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined', '-fno-sanitize-recover=all',
                        HERE/'negative_pairs.cpp', '-o', negative], check=True)
        tasks = [(negative, h, []) for h in range(49,68)]
        tasks.extend((binary, h, ['--opposite-wide']) for h in range(80,87))
        tasks.extend((binary, h, ['--opposite-normalized']) for h in range(80,90))
        if HOMOGENEOUS_ORDERS:
            tasks.append((binary, 68, ['--exterior']))
            tasks.extend((binary, h, []) for h in range(49, 68))
        for shape, words in MIXED_ORDERS.items():
            flexible=0
            for word in words:
                flexible |= word ^ words[0]
            tasks.extend((binary, h, [shape, str(words[0]), str(flexible)]) for h in range(80,87))
        with ProcessPoolExecutor(workers) as pool:
            for line in pool.map(check_band, tasks):
                print(line, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    check(parser.parse_args().workers)
