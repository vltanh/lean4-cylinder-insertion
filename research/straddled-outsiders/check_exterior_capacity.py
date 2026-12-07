"""Check the same-sign exterior bounds at a wide parallel pair."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from check_outside_graph import GRID, SCALE, boxes, sine_table

HERE = Path(__file__).resolve().parent
CASES = ((76, 4), (87, 3))


def check_case(executable, width, count):
    vertices = list(boxes(width * GRID, 4, 15, 8))
    rows = [f'{GRID} {SCALE}']
    rows.extend(f'{low} {high}' for low, high in sine_table())
    rows.append(f'{len(vertices)} {count}')
    rows.extend(' '.join(map(str, vertex)) for vertex in vertices)
    result = subprocess.run([executable, str(width * GRID)], input='\n'.join(rows) + '\n',
                            text=True, capture_output=True, check=True)
    if result.stdout.strip() != 'excluded':
        raise ValueError(f'Unresolved exterior capacity at {width} degrees')
    return f'{width} degrees, {count} outsiders, {len(vertices)} boxes, {result.stderr.strip()}'


def check(workers):
    with TemporaryDirectory() as directory:
        executable = Path(directory) / 'exterior-capacity'
        subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined',
                        '-fno-sanitize-recover=all', HERE / 'exterior_capacity.cpp',
                        '-o', executable], check=True)
        with ProcessPoolExecutor(workers) as pool:
            results = [pool.submit(check_case, executable, width, count) for width, count in CASES]
            for result in results:
                print(result.result(), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    check(parser.parse_args().workers)
