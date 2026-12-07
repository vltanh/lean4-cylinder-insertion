"""Hall exclusions from certified lower bounds on reflected axis distances."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

from interval import relative_squares
from model import Threshold


REFLECTED = Threshold(Q(3, 4))
DEPENDENCIES = {
    'four-antipodal/check_ten.py': 'a4333f37d8b940e772dd1aad737bdce6563b72cfc888a3187e1f0208698edd60',
    'rotation-kernel/verify.py': '3b860fcf0d3c8224ca01e6b0503d4ef5d1707b77d8669cd7ae2b4807754f971a',
    'rotation-kernel/ten750.json': 'ca9e5018891b799d5f3709b76acb31c58c4fd04235b02d26e0ae0afad723d722',
}


@lru_cache(maxsize=1)
def verify_ten_bound():
    directory = Path(__file__).resolve().parent.parent
    for name, digest in DEPENDENCIES.items():
        if sha256((directory / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Incorrect dependency hash for {name}')
    subprocess.run([sys.executable, '-E', str(directory / 'four-antipodal' / 'check_ten.py')],
                   check=True, stdout=subprocess.PIPE, text=True)


def ratio_lower(numerator, complement):
    """Bound n/(n+c) from below wherever n+c is positive."""
    return (1, 1) if complement == 0 else (numerator, numerator + complement)


@lru_cache(maxsize=8192)
def separated_after_reflection(first, second, distinct=False):
    """Certify separation after reflection, with optional known nonparallel directions."""
    # The reference half-turn preserving direction sends q to (-d,c,-b,a).
    d, c, b, a = relative_squares(first, second)
    if not distinct:
        chord, scale = ratio_lower(b.lo+d.lo, a.hi+c.hi)
        if REFLECTED.violates(4*chord, scale):
            return False
        if b.hi+c.hi == 0 or a.hi+d.hi == 0:
            return True
    n, s = ratio_lower(b.lo, c.hi)
    m, t = ratio_lower(d.lo, a.hi)
    return not REFLECTED.violates(4*n*m, s*t)


def possible_neighbors(boxes):
    frames = (None,) + boxes
    masks = [0] * len(frames)
    for i, first in enumerate(frames):
        for j in range(i+1, len(frames)):
            if not separated_after_reflection(first, frames[j]):
                masks[i] |= 1 << j
                masks[j] |= 1 << i
    return masks


def has_hall_cutoff(boxes, threshold):
    return len(boxes) == 8 and (threshold.violates(REFLECTED.square, 1) or threshold.distance == REFLECTED.distance)


def verify_hall(boxes, threshold, proof):
    if not has_hall_cutoff(boxes, threshold) or not isinstance(proof, list) or len(proof) != 2:
        return False
    rows, columns = proof
    if any(type(mask) is not int or not 0 <= mask < 1 << 9 for mask in (rows, columns)):
        return False
    if bin(columns).count('1') >= bin(rows).count('1'):
        return False
    if any(mask & ~columns for i, mask in enumerate(possible_neighbors(boxes)) if rows & (1 << i)):
        return False
    verify_ten_bound()
    return True


def suggest_hall(boxes, threshold):
    if not has_hall_cutoff(boxes, threshold):
        return None
    edges = possible_neighbors(boxes)
    matched = [-1] * len(edges)

    def augment(row, seen):
        for column in range(len(edges)):
            if column not in seen and edges[row] & (1 << column):
                seen.add(column)
                if matched[column] == -1 or augment(matched[column], seen):
                    matched[column] = row
                    return True
        return False

    if all(augment(row, set()) for row in range(len(edges))):
        return None
    neighbors = [0] * (1 << len(edges))
    for rows in range(1, len(neighbors)):
        lowest = rows & -rows
        columns = neighbors[rows ^ lowest] | edges[lowest.bit_length()-1]
        neighbors[rows] = columns
        if bin(columns).count('1') < bin(rows).count('1'):
            verify_ten_bound()
            return {'hall': [rows, columns]}
    raise ArithmeticError('No deficient Hall set for the unmatched graph')
