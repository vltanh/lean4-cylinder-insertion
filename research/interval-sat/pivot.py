"""Anchor a nine-axis search at one endpoint of a close direction pair."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

from interval import relative_squares


CUTOFF = Q(70711, 100000)
CLEARANCE = Q(153, 200)
DEPENDENCIES = {
    'verify.py': '3b860fcf0d3c8224ca01e6b0503d4ef5d1707b77d8669cd7ae2b4807754f971a',
    'nine.json': '29ce065df3862cadd4e39cd3a8162994817a1c03577061ed18352f9428e99535',
}


@lru_cache(maxsize=1)
def replay_direction_bound():
    directory = Path(__file__).resolve().parent.parent / 'rotation-kernel'
    for name, digest in DEPENDENCIES.items():
        if sha256((directory / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Incorrect direction-certificate dependency hash for {name}')
    program = (
        'from fractions import Fraction as Q\n'
        'from verify import generate, check\n'
        'for p in generate("nine.json", 9):\n'
        '    check(p, Q(70711, 100000), clearance=Q(153, 200))\n'
    )
    subprocess.run([sys.executable, '-E', '-c', program], cwd=directory, check=True,
                   stdout=subprocess.PIPE, text=True)


def validate_pivot_threshold(threshold, axes):
    if axes != 9 or not (threshold.distance == CLEARANCE or threshold.violates(CLEARANCE**2, 1)):
        raise ValueError('The direction-pair bound requires nine axes at clearance at least 153/200')
    replay_direction_bound()


def may_be_close_to_anchor(box):
    """Decide whether the box can have |u_z| strictly above the pivot cutoff."""
    a, b, c, d = relative_squares(None, box)
    positive_upper, negative_lower = a.hi+d.hi, b.lo+c.lo
    negative_upper, positive_lower = b.hi+c.hi, a.lo+d.lo
    return (
        (positive_upper-negative_lower)*CUTOFF.denominator > (positive_upper+negative_lower)*CUTOFF.numerator
        or (negative_upper-positive_lower)*CUTOFF.denominator > (negative_upper+positive_lower)*CUTOFF.numerator
    )


def pivot_mask(leaves, boxes):
    return sum(1 << index for index, key in enumerate(leaves) if may_be_close_to_anchor(boxes[key]))
