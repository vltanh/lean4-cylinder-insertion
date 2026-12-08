"""Closed coordinate covers for a 45-degree pair and a wide parallel pair."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from exterior_limit import _sign_counts, counts
from signed_pair import band_input, exterior_bounds


# Layout, determinant word, freely varying bits, unordered exterior counts at B.
FAMILIES = (
    ('0233333-000000012230111010001', 4748221686, 547694631, 2, 2),
    ('0233333-000000022330101110011', 50364542, 0, 1, 2),
    ('0233333-000000022330101110011', 535919616, 0, 1, 2),
)


def covers(shape, word):
    if type(word) is not int or not 0 <= word < 1 << 35:
        return False
    for layout, representative, free, low, high in FAMILIES:
        if shape != layout or counts(shape)[:2] != (0, 7-low-high):
            continue
        # Reversing all seven oriented directions complements every triple.
        if any(not ((candidate ^ representative) & ~free) for candidate in (word, word ^ ((1 << 35)-1))):
            return (1, low, high) in set(_sign_counts(shape, word))
    return False


def check(workers):
    if workers < 1:
        raise ValueError('Expected a positive worker count')
    with TemporaryDirectory() as directory:
        work = Path(directory)
        binary = work/'normalized-pair'
        source = Path(__file__).with_name('signed_pair.cpp')
        subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined', '-fno-sanitize-recover=all',
                        source, '-o', binary], check=True)
        cases = []
        for index, (shape, word, free, low, high) in enumerate(FAMILIES):
            if not covers(shape, word):
                raise ValueError(f'Unregistered normalized layout {shape} {word}')
            min_positive, max_positive, lower, upper = exterior_bounds(low, high)
            fixture = work/f'case-{index}'
            fixture.write_text(f'{shape} {word} {free} {min_positive} {max_positive} 180 180\n')
            cases.extend((fixture, h) for h in range(lower, upper))

        def exclude(job):
            fixture, h = job
            result = subprocess.run([binary, str(h), fixture, '0', '1'], input=band_input(h),
                                    capture_output=True, check=True)
            fields = result.stdout.split()
            if len(fields) != 4 or fields[0] != b'excluded' or int(fields[1]) <= 0:
                raise ValueError(f'Unresolved normalized pair in {fixture.name}, band {h}')
            return tuple(map(int, fields[1:]))

        with ThreadPoolExecutor(workers) as pool:
            parts = list(pool.map(exclude, cases))
        print(f'Excluded {len(cases)} normalized pair bands with {sum(p[2] for p in parts)} interval boxes.', flush=True)
