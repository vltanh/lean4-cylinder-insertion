"""Anchor a nine-axis search at one endpoint of a close direction pair."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

from interval import relative_squares
from model import Box


CUTOFF = Q(4, 5)
EULER_CUTOFF = Q(70711, 100000)
CLEARANCE = Q(153, 200)
VERIFIER_HASH = '3b860fcf0d3c8224ca01e6b0503d4ef5d1707b77d8669cd7ae2b4807754f971a'
TRIANGLE_HASHES = {
    'check_direction.py': '462f24e9ea442b9101fbe2c49c8ca6070e4d4b2667f807dfa1328a73d63c2cb6',
    'polynomial.py': '00c3f25a4be3bab5278077b30dc84b327866d6c0d09673c65a338ee3571491df',
}
CERTIFICATES = {
    CUTOFF: TRIANGLE_HASHES | {
        'nine-direction-4-5.json': '5d6f11093e165fed82ccfcf86a502cdf23614cdc2263065e80b29db6ce0e6a63',
    },
    Q(39, 50): TRIANGLE_HASHES | {
        'nine-direction-39-50.json': '1f3719eb984756850990a5176b362aa29b59690af782a55c2c4bf03030cd60fd',
    },
    EULER_CUTOFF: {
        'nine.json': '29ce065df3862cadd4e39cd3a8162994817a1c03577061ed18352f9428e99535',
    },
}


@lru_cache(maxsize=2)
def replay_direction_bound(cutoff):
    if cutoff not in CERTIFICATES:
        raise ValueError('Unsupported direction-pair cutoff')
    directory = Path(__file__).resolve().parent.parent / 'rotation-kernel'
    for name, digest in (CERTIFICATES[cutoff] | {'verify.py': VERIFIER_HASH}).items():
        if sha256((directory / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Incorrect direction-certificate dependency hash for {name}')
    if cutoff != EULER_CUTOFF:
        args = ['check_direction.py', str(cutoff)]
    else:
        program = (
            'from fractions import Fraction as Q\n'
            'from verify import generate, check\n'
            'for p in generate("nine.json", 9):\n'
            '    check(p, Q(70711, 100000), clearance=Q(153, 200))\n'
        )
        args = ['-c', program]
    subprocess.run([sys.executable, '-E', *args], cwd=directory, check=True,
                   stdout=subprocess.PIPE, text=True)


def validate_pivot_threshold(threshold, axes, cutoff=CUTOFF):
    if axes != 9 or not (threshold.distance == CLEARANCE or threshold.violates(CLEARANCE**2, 1)):
        raise ValueError('The direction-pair bound requires nine axes at clearance at least 153/200')
    replay_direction_bound(cutoff)


def may_be_close_to_anchor(box, cutoff=CUTOFF):
    """Decide whether the box can have |u_z| strictly above the pivot cutoff."""
    a, b, c, d = relative_squares(None, box)
    positive_upper, negative_lower = a.hi+d.hi, b.lo+c.lo
    negative_upper, positive_lower = b.hi+c.hi, a.lo+d.lo
    return (
        (positive_upper-negative_lower)*cutoff.denominator > (positive_upper+negative_lower)*cutoff.numerator
        or (negative_upper-positive_lower)*cutoff.denominator > (negative_upper+positive_lower)*cutoff.numerator
    )


def canonical_pivot_box(box, reverse_fourth):
    """Intersect a chart box with the closed canonical sign ranges."""
    if box.chart == 0 or (box.chart == 3 and not reverse_fourth):
        signs = (1, 1, 1)
    elif box.chart == 1 and reverse_fourth:
        signs = (1, -1, -1)
    else:
        return None
    bounds = tuple((max(lo, 0), hi) if sign > 0 else (lo, min(hi, 0))
                   for sign, (lo, hi) in zip(signs, box.intervals))
    if any(lo > hi for lo, hi in bounds):
        return None
    return Box(box.chart, bounds)


def may_be_canonical_pivot(box, cutoff, reverse_fourth):
    """Enclose the close pivot after fixing its quaternion signs."""
    clipped = canonical_pivot_box(box, reverse_fourth)
    if clipped is None:
        return False
    a, b, c, d = relative_squares(None, clipped)
    if box.chart == 1:
        numerator, complement = b.hi+c.hi, a.lo+d.lo
    else:
        numerator, complement = a.hi+d.hi, b.lo+c.lo
    return (numerator-complement)*cutoff.denominator > (numerator+complement)*cutoff.numerator


def pivot_mask(leaves, boxes, cutoff=CUTOFF, canonical=False, reverse_fourth=False):
    if canonical:
        return sum(1 << index for index, key in enumerate(leaves)
                   if may_be_canonical_pivot(boxes[key], cutoff, reverse_fourth))
    return sum(1 << index for index, key in enumerate(leaves) if may_be_close_to_anchor(boxes[key], cutoff))


def direction_dot_bounds(first, second):
    """Enclose the absolute direction dot product of an axis pair."""
    a, b, c, d = relative_squares(first, second)
    plo, phi = a.lo + d.lo, a.hi + d.hi
    nlo, nhi = b.lo + c.lo, b.hi + c.hi
    lo = Q(plo - nhi, plo + nhi) if nhi else Q(1)
    hi = Q(phi - nlo, phi + nlo) if phi else Q(-1)
    return max(lo, -hi, 0), max(-lo, hi)
