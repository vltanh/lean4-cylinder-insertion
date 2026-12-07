"""Anchor a nine-axis search at one endpoint of a close direction pair."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

from interval import relative_squares


CUTOFF = Q(39, 50)
EULER_CUTOFF = Q(70711, 100000)
CLEARANCE = Q(153, 200)
VERIFIER_HASH = '3b860fcf0d3c8224ca01e6b0503d4ef5d1707b77d8669cd7ae2b4807754f971a'
CERTIFICATES = {
    CUTOFF: {
        'check_direction.py': '565a1761fefe93e02ffc6faa3361aebb2a23ac593d1b7e45dbab1d4fddce1573',
        'polynomial.py': '00c3f25a4be3bab5278077b30dc84b327866d6c0d09673c65a338ee3571491df',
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
    if cutoff == CUTOFF:
        args = ['check_direction.py']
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


def pivot_mask(leaves, boxes, cutoff=CUTOFF):
    return sum(1 << index for index, key in enumerate(leaves) if may_be_close_to_anchor(boxes[key], cutoff))
