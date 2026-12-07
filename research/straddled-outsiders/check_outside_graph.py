"""Check that a wide parallel pair must straddle an outsider among nine axes."""
from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess

from check_capacity import sb

HERE = Path(__file__).resolve().parent
GRID = 32
SCALE = 2**20
CLEARANCE = 7653 * SCALE // 10000

# Effective widths in units of 1/32 degree. The last three entries in each
# record are bearing, inclination and phase bin sizes in degrees.
CASES = ((76*GRID, 6, 4, 15, 6), (2580, 5, 4, 15, 6),
         (2770, 4, 4, 15, 6), (2990, 3, 2, 15, 3))


@lru_cache(maxsize=1)
def sine_table():
    table = []
    for i in range(90*GRID+1):
        lower, upper = sb(Fraction(i, GRID))
        table.append(((lower*SCALE).__floor__(), (upper*SCALE).__ceil__()))
    return table


def sine_upper(index):
    lower, upper = sine_table()[abs(index)]
    return -lower if index < 0 else upper


@lru_cache(maxsize=1)
def phase_keys():
    # Negative upper bounds for cosine form a sorted array.
    keys = [-sine_upper(90*GRID-4*j) for j in range(90*8+1)]
    assert keys == sorted(keys)
    return keys


def phase_limit(width, min_bearing):
    # Magnitudes of bearings and phases are used here.
    target = CLEARANCE - sine_upper(90*GRID-width-min_bearing)
    if target > SCALE:
        return None
    # The bin above the last eligible gridpoint includes intermediate phases.
    return 4*min(90*8, bisect_right(phase_keys(), -target))


def boxes(width, bearing_step, inclination_step, phase_step):
    for a in range(-40, 40, bearing_step):
        end = min(40, a+bearing_step)
        limit = phase_limit(width, GRID*max(0, a, -end))
        if limit is None:
            continue
        for b in range(0, 180, inclination_step):
            for f in range(-65, 65, phase_step):
                low = max(-limit, f*GRID)
                high = min(limit, (f+phase_step)*GRID)
                if low <= high:
                    # The shared geometry uses a phase measured from n cross u.
                    yield (a*GRID, end*GRID, b*GRID, min(180, b+inclination_step)*GRID,
                           90*GRID-high, 90*GRID-low)


def two_point_bound():
    # At H=99.375 degrees bound |bearing|+|phase| to exclude two points.
    width = 3180
    for a in range(0, 40*GRID, 2):
        phase = phase_limit(width, a)
        if phase is not None and 200*(a+2+phase) >= 4498*GRID:
            raise ValueError('Two outsiders survived the narrow positive branch')


def check_case(task):
    executable, (width, size, da, db, df) = task
    vertices = list(boxes(width, da, db, df))
    rows = [f'{GRID} {SCALE}']
    rows.extend(f'{low} {high}' for low, high in sine_table())
    rows.append(f'{len(vertices)} {size}')
    rows.extend(' '.join(map(str, vertex)) for vertex in vertices)
    result = subprocess.run([executable], input='\n'.join(rows)+'\n',
                            text=True, capture_output=True, check=True)
    if result.stdout.strip() != f'{len(vertices)} boxes, {size} outsiders, excluded':
        raise ValueError(f'Unexpected graph result for effective width {Fraction(width, GRID)}')
    return len(vertices)


def check(workers):
    d = Fraction(7653, 10000)
    assert sb(76)[0] * sb(40)[0] > 1-d+sb(14)[1]
    assert d-sb(14)[1] > sb(25)[1]
    assert 2*sb(Fraction(2249, 100))[1] < d
    two_point_bound()
    with TemporaryDirectory() as directory:
        executable = Path(directory) / 'outside-graph'
        subprocess.run(['c++', '-O3', '-std=c++17', '-fsanitize=undefined',
                        '-fno-sanitize-recover=all', HERE/'outside_graph.cpp',
                        '-o', executable], check=True)
        with ProcessPoolExecutor(workers) as pool:
            total = sum(pool.map(check_case, [(executable, case) for case in CASES]))
    print(f'Excluded seven outside axes at every pivot width from 152 to 180 degrees '
          f'using four graphs with {total} boxes and the two-point bound.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    check(parser.parse_args().workers)
