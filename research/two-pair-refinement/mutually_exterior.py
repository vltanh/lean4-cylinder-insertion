"""Two segregated pairs, each straddling a common singleton."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from signed_pair import band_input
from check_capacity import sb
from check_paired_orders import vertices
from check_two_incoming import sine_table
from exterior_limit import _sign_counts

WIDE_PIVOT = '1233333-000222022221001010010'
NARROW_PIVOT = '2133333-002222022220011001101'
SWAPPED = '1233333-002222022220011001101'


def covers(shape, word):
    if type(word) is not int or not 0 <= word < 1 << 35:
        return False
    if shape == WIDE_PIVOT:
        required = {(0, 0, 4), (1, 1, 2)}
    elif shape == NARROW_PIVOT:
        required = {(0, 1, 2), (1, 0, 3)}
    elif shape == SWAPPED:
        required = {(0, 0, 3), (1, 1, 2)}
    else:
        return False
    return set(_sign_counts(shape, word)) == required


def check(workers):
    if workers < 1:
        raise ValueError('Expected a positive worker count')
    d = Fraction(7653, 10000)
    def cosine(angle):
        return sb(90 - Fraction(angle))[1]

    assert cosine(Fraction(99, 2)) < d
    assert 2*(1-d)**2 < 1
    assert cosine(76) + cosine(59) < d
    assert cosine(Fraction(99, 2)) + cosine(Fraction(167, 2)) < d
    assert sb(59)[1] * cosine(27) < d
    assert (2*(1-d))**2 * (1-(1-d)**2) < (Fraction(58,100) * sb(Fraction(107,2))[0])**2
    source = Path(__file__).with_name('signed_pair.cpp')
    with TemporaryDirectory() as directory:
        work = Path(directory)
        binary = work/'separated-pairs'
        subprocess.run(['c++', '-std=c++17', '-O3', '-fsanitize=undefined', '-fno-sanitize-recover=all',
                        source, '-o', binary], check=True)
        for shape, count, width_min, width_max, first, last in (
                (WIDE_PIVOT, 1, 396, 472, 76, 84), (NARROW_PIVOT, 0, 608, 668, 49, 59)):
            # Reversing all seven directions complements all 35 bits. The sole fixed bit
            # therefore leaves every unoriented direction order covered.
            case = work/'case'
            case.write_text(f'{shape} 0 {(1 << 35) - 2} {count} {count} {width_min} {width_max}\n')
            for h in range(first, last):
                if shape == NARROW_PIVOT:
                    rows = list(vertices(h))
                    lines = [sine_table(), str(len(rows))]
                    lines.extend(' '.join(map(str, row)) for row in rows)
                    data = ('\n'.join(lines) + '\n').encode()
                else:
                    data = band_input(h)

                def verify(shard):
                    cmd = [binary, str(h), case, str(shard), '6']
                    result = subprocess.run(cmd, input=data, capture_output=True, check=True)
                    fields = result.stdout.split()
                    if len(fields) != 4 or fields[0] != b'excluded':
                        raise ValueError(f'Unresolved exterior layout at {h} degrees, shard {shard}')
                    return tuple(map(int, fields[1:]))

                with ThreadPoolExecutor(workers) as pool:
                    parts = list(pool.map(verify, range(6)))
                if len({part[0] for part in parts}) != 1 or parts[0][0] <= 0:
                    raise ValueError('Exterior pair enumeration disagrees between shards')
                print(shape, h, sum(t[1] for t in parts), sum(t[2] for t in parts), flush=True)
