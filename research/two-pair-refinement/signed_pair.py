"""Check signed coordinates for two nested parallel pairs and five singletons."""
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / name) for name in ('straddled-outsiders', 'three-doublets')]
from check_two_incoming import vertices
from check_six import sine_table
from exterior_limit import _sign_counts, counts

# Each entry gives a layout, one determinant word, its freely varying bits,
# and the two unordered counts of exterior signs at B.
FAMILIES = (
    ('2233333-200002012320001000010', 2909054306, 8859224196, 2, 2),
    ('1233333-200022012220100100010', 2359372452, 12919275532, 2, 2),
    ('2233333-200002022321111001101', 12221202686, 12919349284, 1, 2),
    ('2233333-200022022030010100111', 4318042770, 17448599556, 2, 2),
    ('1233333-200002001220001100010', 31908920100, 536871168, 2, 3),
    ('2233333-200022002030010101111', 4301265810, 17448600076, 2, 3),
    ('2233333-200022002020001110010', 9066450018, 26608702092, 2, 3),
    ('1233333-200022022021111101100', 8453994828, 32, 1, 3),
    ('2233333-200022023010010101111', 9334888546, 32515063812, 2, 3),
    ('2233333-200002001220001110001', 25374103954, 12918555180, 2, 3),
    ('1233333-200002001221011101010', 31372048940, 838861760, 2, 3),
    ('1233333-200002012220110110001', 3298929316, 33554444, 2, 2),
    ('2233333-200002022300001100111', 3530390162, 30367653892, 2, 2),
    ('2233333-200002022300000101100', 5522872338, 26039132708, 1, 3),
    ('2233333-200002022300000101100', 3068266476, 25770699264, 1, 3),
    ('2233333-200022223010000101000', 11454295324, 33018348192, 2, 2),
    ('2233333-200022223010000101101', 6085586204, 33018348192, 2, 2),
    ('2233333-200002002301000111101', 21986174062, 12923538060, 2, 3),
    ('2233333-200022223010000001001', 2059316404, 22280405544, 2, 2),
    ('2233333-200022223010100101100', 10917424468, 4832100488, 2, 2),
    ('2233333-200002001220010101111', 746265698, 30903667276, 2, 3),
    ('1233333-200002022200111010001', 34057361516, 82432, 2, 2),
    ('1233333-200002022200111010001', 5752510828, 278528, 1, 3),
    ('2233333-200002002300000111001', 9062900834, 25808439948, 2, 3),
    ('2233333-200002002300000111001', 8118540700, 30065656352, 2, 3),
    ('2233333-200022223010001100000', 6856781112, 23891018272, 2, 2),
    ('2233333-200022223010001100101', 14104538392, 32481509920, 2, 2),
    ('2233333-200022223010001100101', 16252468504, 268698144, 1, 3),
    ('1233333-200002022200111111001', 33519860204, 197120, 2, 2),
    ('2233333-200022223020011100011', 28503091480, 268698272, 1, 2),
    ('2233333-200222020121010111010', 7993302142, 26609222144, 2, 3),
    ('2233333-200222020121110101100', 20643552874, 4563698180, 2, 3),
    ('2233333-200222230220101001111', 11415472418, 19227640644, 1, 2),
    ('2233333-200222230021010000100', 23339932462, 32772, 2, 2),
    ('1233333-200002022220011101101', 8453626348, 8590483968, 1, 2),
    ('1233333-200222020221101110110', 9175104488, 17180655620, 2, 2),
    ('2233333-200022023021110011010', 14254635248, 537428640, 1, 3),
    ('2233333-200222230010001011111', 27455397170, 6476038144, 2, 3),
    ('1233333-200002002201010101000', 3455803776, 21777844256, 2, 3),
    ('1233333-200022002021001111000', 26707754976, 0, 2, 3),
    ('1233333-200022022020001100110', 26288843884, 4096, 2, 2),
    ('2233333-200002022300000100110', 11121370476, 17180723200, 1, 3),
    ('2233333-200002022300000100110', 6059743890, 17214275620, 1, 3),
    ('2233333-200022023010001101101', 8119713052, 32783209120, 2, 3),
    ('2233333-200002022300000100111', 1069524332, 25774893056, 2, 2),
    ('2233333-200002022300000100111', 7523400338, 30065664036, 2, 2),
    ('2233333-200022002031010101011', 9167215550, 21475099180, 2, 3),
    ('2233333-200022223010001100010', 19393294264, 1879869088, 1, 3),
    ('2233333-200022223010001100111', 17245581240, 806126240, 1, 3),
    ('1233333-200002002200011110010', 12582131820, 16640, 2, 3),
    ('1233333-200002002201010101001', 20635148672, 4597252096, 2, 3),
    ('1233333-200022022030110011010', 32744111724, 0, 2, 2),
    ('2233333-200022023000001101111', 10978941538, 268959872, 2, 3),
    ('2233333-200022223020110111010', 14792030548, 672, 1, 2),
)
INCOMING_SIGN_COUNTS = {
    ('2233333-200002001220001110001', 25374103954, 12918555180, 2, 3): (2, 2),
    ('1233333-200002001221011101010', 31372048940, 838861760, 2, 3): (0, 4),
    ('1233333-200002012220110110001', 3298929316, 33554444, 2, 2): (0, 4),
    ('2233333-200002022300001100111', 3530390162, 30367653892, 2, 2): (2, 2),
    ('2233333-200002022300000101100', 5522872338, 26039132708, 1, 3): (2, 2),
    ('2233333-200002022300000101100', 3068266476, 25770699264, 1, 3): (1, 3),
    ('2233333-200022223010000101000', 11454295324, 33018348192, 2, 2): (1, 2),
    ('2233333-200022223010000101101', 6085586204, 33018348192, 2, 2): (1, 2),
    ('2233333-200002002301000111101', 21986174062, 12923538060, 2, 3): (2, 2),
    ('2233333-200022223010000001001', 2059316404, 22280405544, 2, 2): (1, 2),
    ('2233333-200022223010100101100', 10917424468, 4832100488, 2, 2): (1, 2),
    ('2233333-200002001220010101111', 746265698, 30903667276, 2, 3): (2, 2),
    ('1233333-200002022200111010001', 34057361516, 82432, 2, 2): (0, 4),
    ('1233333-200002022200111010001', 5752510828, 278528, 1, 3): (0, 4),
    ('2233333-200002002300000111001', 9062900834, 25808439948, 2, 3): (2, 2),
    ('2233333-200002002300000111001', 8118540700, 30065656352, 2, 3): (1, 3),
    ('2233333-200022223010001100000', 6856781112, 23891018272, 2, 2): (1, 2),
    ('2233333-200022223010001100101', 14104538392, 32481509920, 2, 2): (1, 2),
    ('2233333-200022223010001100101', 16252468504, 268698144, 1, 3): (1, 2),
    ('1233333-200002022200111111001', 33519860204, 197120, 2, 2): (0, 4),
    ('2233333-200022223020011100011', 28503091480, 268698272, 1, 2): (1, 2),
    ('2233333-200222020121010111010', 7993302142, 26609222144, 2, 3): (1, 1),
    ('2233333-200222020121110101100', 20643552874, 4563698180, 2, 3): (1, 1),
    ('2233333-200222230220101001111', 11415472418, 19227640644, 1, 2): (1, 1),
    ('2233333-200222230021010000100', 23339932462, 32772, 2, 2): (1, 1),
    ('1233333-200002022220011101101', 8453626348, 8590483968, 1, 2): (0, 4),
    ('1233333-200222020221101110110', 9175104488, 17180655620, 2, 2): (0, 2),
    ('2233333-200022023021110011010', 14254635248, 537428640, 1, 3): (1, 2),
    ('2233333-200222230010001011111', 27455397170, 6476038144, 2, 3): (1, 1),
    ('1233333-200002002201010101000', 3455803776, 21777844256, 2, 3): (0, 4),
    ('1233333-200022002021001111000', 26707754976, 0, 2, 3): (0, 3),
    ('1233333-200022022020001100110', 26288843884, 4096, 2, 2): (0, 3),
    ('2233333-200002022300000100110', 11121370476, 17180723200, 1, 3): (1, 3),
    ('2233333-200002022300000100110', 6059743890, 17214275620, 1, 3): (2, 2),
    ('2233333-200022023010001101101', 8119713052, 32783209120, 2, 3): (1, 2),
    ('2233333-200002022300000100111', 1069524332, 25774893056, 2, 2): (1, 3),
    ('2233333-200002022300000100111', 7523400338, 30065664036, 2, 2): (2, 2),
    ('2233333-200022002031010101011', 9167215550, 21475099180, 2, 3): (1, 2),
    ('2233333-200022223010001100010', 19393294264, 1879869088, 1, 3): (1, 2),
    ('2233333-200022223010001100111', 17245581240, 806126240, 1, 3): (1, 2),
    ('1233333-200002002200011110010', 12582131820, 16640, 2, 3): (0, 4),
    ('1233333-200002002201010101001', 20635148672, 4597252096, 2, 3): (0, 4),
    ('1233333-200022022030110011010', 32744111724, 0, 2, 2): (0, 3),
    ('2233333-200022023000001101111', 10978941538, 268959872, 2, 3): (1, 2),
    ('2233333-200022223020110111010', 14792030548, 672, 1, 2): (1, 2),
}
SHARDS = 4


def exterior_bounds(low, high):
    # A wide pair has at most two positive and at most three negative feet.
    # With three feet on one side its sign must be negative.
    minimum_positive = low
    maximum_positive = low if high == 3 else high
    first_band = 80 if minimum_positive >= 2 else 76
    last_endpoint = 87 if low + high - maximum_positive >= 3 else 90
    return minimum_positive, maximum_positive, first_band, last_endpoint


def covers(shape, word):
    if type(word) is not int or not 0 <= word < 1 << 35:
        return False
    for layout, fixed, free, low, high in FAMILIES:
        if layout != shape or ((word ^ fixed) & ~free):
            continue
        if shape[1] != '2' or counts(shape)[1] != 7 - low - high:
            return False
        signs = set(_sign_counts(shape, word))
        incoming = INCOMING_SIGN_COUNTS.get((layout, fixed, free, low, high))
        if (1, low, high) in signs and (incoming is None or (0, *incoming) in signs):
            return True
    return False


@cache
def band_input(half_width):
    rows = list(vertices(half_width))
    return ('\n'.join([sine_table(), str(len(rows)), *(' '.join(map(str, r)) for r in rows)]) + '\n').encode()


def check(workers):
    from nested_pivots import check_constant
    if workers < 1:
        raise ValueError('Expected a positive worker count')
    check_constant()
    with TemporaryDirectory() as directory:
        work = Path(directory)
        binary = work / 'nested-pair'
        subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined', '-fno-sanitize-recover=all',
                        HERE / 'signed_pair.cpp', '-o', binary], check=True)
        cases = []
        for index, (shape, word, free, low, high) in enumerate(FAMILIES):
            if not covers(shape, word):
                raise ValueError(f'Invalid nested pair layout {shape}')
            path = work / f'case-{index}'
            minimum, maximum, lower, upper = exterior_bounds(low, high)
            incoming = INCOMING_SIGN_COUNTS.get((shape, word, free, low, high))
            # Bounds use quarter degrees. Four exterior feet on the same side
            # require width below 152 degrees. Two on each side require at
            # least two positive feet and consequently width above 161.25.
            incoming_min = 608 if shape[0] == '2' else 396
            incoming_max = 720
            if incoming is not None:
                outer_low, outer_high = incoming
                if outer_low >= 2:
                    incoming_min = 645
                if outer_high == 3:
                    incoming_max = 696
                elif outer_high >= 4:
                    incoming_max = 608
            path.write_text(f'{shape} {word} {free} {minimum} {maximum} {incoming_min} {incoming_max}\n')
            cases.append((path, lower, upper))
        for half_width in range(76, 90):
            data = band_input(half_width)
            def verify(job):
                path, shard = job
                result = subprocess.run([binary, str(half_width), path, str(shard), str(SHARDS)],
                                        input=data, capture_output=True)
                fields = result.stdout.split()
                if result.returncode or len(fields) != 4 or fields[0] != b'excluded':
                    raise ValueError(f'Unresolved {path.name} in band {half_width}, shard {shard}: '
                                     f'{result.stdout.decode().strip()} {result.stderr.decode().strip()}')
                return tuple(map(int, fields[1:]))
            for index, (path, lower, upper) in enumerate(cases):
                if not lower <= half_width < upper:
                    continue
                with ThreadPoolExecutor(max_workers=workers) as pool:
                    rows = list(pool.map(verify, ((path, shard) for shard in range(SHARDS))))
                if len({r[0] for r in rows}) != 1 or rows[0][0] == 0:
                    raise ValueError('Inconsistent incoming pair enumeration')
                print(f'Layout {index}, half-width {half_width}–{half_width+1}, '
                      f'{sum(r[1] for r in rows)} tuples, {sum(r[2] for r in rows)} interval boxes', flush=True)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    check(parser.parse_args().workers)
