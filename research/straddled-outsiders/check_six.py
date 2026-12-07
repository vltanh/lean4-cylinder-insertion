"""Exclude six straddled outsiders over the full pivot-width interval."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess

from check_capacity import check as check_capacity, phase_strips, sb


HERE = Path(__file__).resolve().parent
GRID = 32
SCALE = 2**20


@lru_cache(maxsize=1)
def sine_table():
    rows = [f'{GRID} {SCALE}']
    for angle in range(90 * GRID + 1):
        lower, upper = sb(Fraction(angle, GRID))
        rows.append(f'{(lower*SCALE).__floor__()} {(upper*SCALE).__ceil__()}')
    return '\n'.join(rows)


def boxes(half_width, bearing_step, inclination_step, phase_step):
    # Pool the existing outward eighth-degree strips in each closed bearing bin.
    strips = {}
    for h in range(8 * half_width, 8 * (half_width + 1)):
        for a, low, high in phase_strips(h):
            index = (a + 41 * 8) // (8 * bearing_step)
            if index in strips:
                old_low, old_high = strips[index]
                low, high = min(low, old_low), max(high, old_high)
            strips[index] = low, high

    for index, (low, high) in sorted(strips.items()):
        a = -41 + bearing_step * index
        for b in range(0, 180, inclination_step):
            for f in range(-14, 14, phase_step):
                left = max(low, 8 * f)
                right = min(high, 8 * (f + phase_step), 8 * 14)
                if left <= right:
                    yield (a * GRID, min(a + bearing_step, 41) * GRID,
                           b * GRID, min(b + inclination_step, 180) * GRID,
                           4 * left, 4 * right)


def check_interval(task):
    executable, width, steps = task
    vertices = list(boxes(width, *steps))
    rows = [sine_table(), str(len(vertices))]
    rows.extend(' '.join(map(str, box)) for box in vertices)
    output = subprocess.run([executable, str(width)], input='\n'.join(rows) + '\n', text=True,
                            capture_output=True, check=True)
    if output.stdout.strip() != f'{len(vertices)} boxes, excluded':
        raise ValueError(f'Unexpected replay result for half-width {width}')
    return width, len(vertices), output.stderr.strip()


def check(workers):
    # Half-width below 63 degrees is already excluded by the path bound.
    check_capacity()
    cases = [(h, (5, 8, 6) if h <= 80 or h == 89 else (4, 6, 4))
             for h in range(63, 90)]
    with TemporaryDirectory() as directory:
        executable = Path(directory) / 'six-outsiders'
        subprocess.run(['c++', '-O3', '-std=c++17', '-fsanitize=undefined',
                        '-fno-sanitize-recover=all', HERE/'six_outsiders.cpp',
                        '-o', executable], check=True)
        tasks = [(executable, h, steps) for h, steps in cases]
        with ProcessPoolExecutor(workers) as pool:
            for width, count, detail in pool.map(check_interval, tasks):
                print(f'{width}–{width + 1} degrees, {count} boxes, {detail}', flush=True)
    print('All 27 half-width bins exclude six straddled outsiders.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    check(parser.parse_args().workers)
