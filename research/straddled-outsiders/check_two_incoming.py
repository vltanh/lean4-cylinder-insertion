"""Replay determinant-order exclusions for nine axes with two incoming doublets."""
import argparse
from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_six import boxes, sine_table, GRID, SCALE
from check_capacity import sb
from check_outside_graph import check as check_outside


HERE = Path(__file__).resolve().parent
# The explicit words are in the six-direction determinant bit order.
ORDERS = {
    '122333-220002001221011': (70142, 78334),
    '122333-220002002220011': (4606, 70142, 78334),
}


# A homogeneous pair, an incoming pair, and a wide pivot.
MIXED_ORDERS = {
    '012333-000002033213000': (312079,),
    '012333-000002003123100': (81412,),
}


@lru_cache(None)
def upper_sine(index):
    lo, hi = sb(Fraction(abs(index), GRID))
    return ((hi if index >= 0 else -lo)*SCALE).__ceil__()


def vertices(h):
    # Mixed coordinates use the equatorial outward bearing for straddled axes
    # and the midpoint-facing bearing for both kinds of exterior axes.
    for box in boxes(h, 8, 18, 12):
        for branch in (1,-1):
            yield (*box, branch, 0)

    keys = [-upper_sine(90*GRID-4*j) for j in range(90*8+1)]
    for sign, H in ((1, 179-h), (-1, h)):
        for left in range(-41, 41, 8):
            right = min(41, left+8)
            minimum = max(0, left, -right)
            target = SCALE*7653//10000-upper_sine((90-H-minimum)*GRID)
            if target > SCALE:
                continue
            limit = min(720, bisect_right(keys, -target))*4
            for tilt in range(0, 180, 18):
                for phase in range(-90, 90, 12):
                    low, high = max(-limit, phase*GRID), min(limit, (phase+12)*GRID)
                    if low <= high:
                        yield ((left+90)*GRID, (right+90)*GRID, tilt*GRID, (tilt+18)*GRID,
                               sign*90*GRID+low, sign*90*GRID+high, 1, sign)


def check_band(task):
    binary, width, shape, words = task
    flexible = 0
    for word in words:
        flexible |= words[0] ^ word
    cover = list(vertices(width))
    rows = [sine_table(), str(len(cover)), *[' '.join(map(str, v)) for v in cover]]
    proc = subprocess.run([binary, str(width), shape, str(words[0]), str(flexible)],
                          input='\n'.join(rows)+'\n', text=True, capture_output=True, check=True)
    if proc.stdout.strip() != 'excluded':
        raise ValueError(f'Unresolved {shape} in band {width}')
    return f'{shape} {width}–{width+1} degrees, {proc.stderr.strip()}'


def check(workers, mixed=False):
    sys.path.insert(0, str(HERE.parent/'two-pair-refinement'))
    from nested_pivots import check_constant
    check_constant()
    check_outside(workers)
    if mixed:
        from check_exterior_capacity import check as check_exterior_capacity
        check_exterior_capacity(workers)
    with TemporaryDirectory() as temp:
        binary = Path(temp)/'two-incoming'
        subprocess.run(['c++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all',
                        HERE/'two_incoming.cpp','-o',binary], check=True)
        orders = MIXED_ORDERS if mixed else ORDERS
        upper = 87 if mixed else 90
        tasks = [(binary, h, shape, words) for shape, words in orders.items() for h in range(80, upper)]
        with ProcessPoolExecutor(workers) as pool:
            for line in pool.map(check_band,tasks):
                print(line,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--mixed', action='store_true',
                        help='check the homogeneous and incoming pair orders')
    options = parser.parse_args()
    check(options.workers, options.mixed)
