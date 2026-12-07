"""Exclude four distinct directions whose reflected pairs all clear 3/4."""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import subprocess
import sys

from interval import relative_squares
from matching import REFLECTED, separated_after_reflection


DEPENDENCIES = {
    'four-antipodal/check_circuits.py': 'f5dcfe4c385a8a0489318028c4f730aeaa2d6ca3cc033056197177011efdb70d',
    'four-antipodal/check_kernels.py': '351e721c8df67b47fa80b1215e75edf6f3fb0dc1a0de9fb799858c129315a68b',
    'four-antipodal/tournament0.json': '8c49d3b36ee7065607b593eed92b136915b46e2c99b166c4af3e51c904f3bdea',
    'four-antipodal/tournament5.json': '636f6cd376109e09eac53db73da79d6c15d3550c22e5b99e601b39fcd3482e5b',
    'rotation-kernel/verify.py': '3b860fcf0d3c8224ca01e6b0503d4ef5d1707b77d8669cd7ae2b4807754f971a',
    'three-doublets/z3replay.py': '2a3b186de2fb7ae25814f1cb8c19ce3d36c27b2f8e89f5ec12bcd9c32d039079',
}


@lru_cache(maxsize=1)
def verify_four_bound():
    directory = Path(__file__).resolve().parent.parent
    for name, digest in DEPENDENCIES.items():
        if sha256((directory / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Incorrect dependency hash for {name}')
    for script in ('check_circuits.py', 'check_kernels.py'):
        subprocess.run([sys.executable, '-E', str(directory / 'four-antipodal' / script)],
                       check=True, stdout=subprocess.PIPE, text=True)


def sufficient_clearance(threshold):
    return threshold.distance == REFLECTED.distance or threshold.violates(REFLECTED.square, 1)


@lru_cache(maxsize=8192)
def compatible_distinct_pair(first, second, distinct):
    if not distinct:
        a, b, c, d = relative_squares(first, second)
        if b.lo + c.lo == 0 or a.lo + d.lo == 0:
            return False
    return separated_after_reflection(first, second, distinct=True)


def verify_inverse_four(boxes, threshold, indices, distinct):
    if (not sufficient_clearance(threshold) or not isinstance(indices, list) or len(indices) != 4
            or any(type(i) is not int or not -1 <= i < len(boxes) for i in indices)
            or any(i >= j for i, j in zip(indices, indices[1:]))):
        return False
    frames = tuple(None if i == -1 else boxes[i] for i in indices)
    if not all(compatible_distinct_pair(first, second, distinct) for first, second in combinations(frames, 2)):
        return False
    verify_four_bound()
    return True


def suggest_inverse_four(boxes, threshold, distinct):
    """Return the indexed boxes needed by the exclusion and a proof relative to them."""
    if not sufficient_clearance(threshold):
        return None
    for indices in combinations(range(-1, len(boxes)), 4):
        frames = tuple(None if i == -1 else boxes[i] for i in indices)
        if all(compatible_distinct_pair(first, second, distinct) for first, second in combinations(frames, 2)):
            verify_four_bound()
            members = tuple(i for i in indices if i != -1)
            proof_indices = ([-1] if indices[0] == -1 else []) + list(range(len(members)))
            return members, {'inverse_four': proof_indices}
    return None
