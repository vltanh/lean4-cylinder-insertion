"""Two segregated pairs, each straddling a common singleton."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import combinations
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


# Layout, representative, varying determinant bits, positive count, first half-width, and exterior sign splits.
WIDE_FAMILIES = (
    ('1233333-000002002320110111010', 18387731454, 17213456899, 2, 80, ((0, 0, 6), (1, 2, 2))),
    ('1233333-000022023221100001000', 82935566, 23085481985, 1, 76, ((0, 0, 5), (1, 1, 2))),
    ('1233333-002033002220101000100', 29745560825, 524297, 1, 76, ((0, 0, 4), (1, 1, 3))),
    ('1233333-000022023221101011001', 453427440, 4832362497, 1, 76, ((0, 0, 5), (1, 1, 2))),
    ('1233333-000022002221000101100', 20668612592, 4563402755, 2, 80, ((0, 0, 5), (1, 2, 2))),
    ('1233333-000202000220010111011', 15972106243, 34374211, 2, 80, ((0, 0, 5), (1, 2, 3))),
    ('1233333-000222022221011100011', 33850112, 30333206529, 1, 76, ((0, 0, 4), (1, 1, 2))),
    ('1233333-000002022321110100010', 1173799806, 17213947905, 1, 76, ((0, 0, 6), (1, 1, 2))),
    ('1233333-000022023221101110101', 33419902478, 4328783873, 1, 76, ((0, 0, 5), (1, 1, 2))),
)

SWAP_TO_WIDE = ('2133333-000022002020010111011', '2133333-000222020330101000100')


def swap_pairs(shape, word):
    """Put the second parallel pair first, retaining the labels of all singleton axes."""
    permutation = (1, 0, 2, 3, 4, 5, 6)
    kinds, codes = shape.split('-')
    pairs = tuple(combinations(range(7), 2))
    crossing = dict(zip(pairs, map(int, codes)))
    swapped_codes = []
    for i, j in pairs:
        a, b = permutation[i], permutation[j]
        code = crossing[min(a, b), max(a, b)]
        if a > b and code // 2:
            code = 2 * (3 - code // 2) + code % 2
        swapped_codes.append(str(code))
    swapped_shape = ''.join(kinds[i] for i in permutation) + '-' + ''.join(swapped_codes)
    triples = sorted(combinations(range(7), 3), key=lambda row: sum(1 << i for i in row))
    indices = {row: index for index, row in enumerate(triples)}
    swapped_word = 0
    for k, row in enumerate(triples):
        original = tuple(permutation[i] for i in row)
        parity = sum(a > b for a, b in combinations(original, 2)) % 2
        old_index = indices[tuple(sorted(original))]
        swapped_word |= ((word >> old_index & 1) ^ parity) << k
    return swapped_shape, swapped_word


def covers(shape, word):
    if type(word) is not int or not 0 <= word < 1 << 35:
        return False
    if shape in SWAP_TO_WIDE:
        shape, word = swap_pairs(shape, word)
    for layout, fixed, free, _, _, signs in WIDE_FAMILIES:
        if layout == shape:
            difference = (word ^ fixed) & ~free
            fixed_bits = ((1 << 35) - 1) & ~free
            # Reversing the global determinant sense complements all 35 signs.
            return difference in (0, fixed_bits) and set(_sign_counts(shape, word)) == set(signs)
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
        unrestricted = (1 << 35) - 2
        cases = [(WIDE_PIVOT, 0, unrestricted, 1, 396, 472, 76, 84),
                 (NARROW_PIVOT, 0, unrestricted, 0, 608, 668, 49, 59)]
        cases.extend((shape, fixed, free, count, 396, 472, start, 84)
                     for shape, fixed, free, count, start, _ in WIDE_FAMILIES)
        for shape, fixed, free, count, width_min, width_max, first, last in cases:
            case = work/'case'
            case.write_text(f'{shape} {fixed} {free} {count} {count} {width_min} {width_max}\n')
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
