"""Relative-quaternion cone bounds for otherwise ambiguous box pairs."""

from fractions import Fraction as Q
from functools import lru_cache

from interval import rotation_error_squared, sqrt_bounds, sqrt_upper
from model import ANCHOR, relative_quaternion, squared_norm


@lru_cache(maxsize=4096)
def center_radius(box):
    center = ANCHOR if box is None else box.center()
    return center, sqrt_upper(rotation_error_squared(box)) / 2


@lru_cache(maxsize=256)
def cone_coefficients(cutoff):
    return sqrt_bounds(cutoff)[0], sqrt_bounds(1-cutoff)[1]


def cone_gap_squared(other, desired, cutoff):
    """Lower bound squared distance to desired² ≥ cutoff times the planar norm squared."""
    lower, upper = cone_coefficients(cutoff)
    return max(0, other*lower - desired*upper)**2


@lru_cache(maxsize=16)
def skew_intervals(target):
    cuts = tuple(Q(i, 16) for i in range(17))
    return tuple((lo, hi, target/hi) for lo, hi in zip(cuts, cuts[1:]) if hi >= target)


def excludes_cones(first, second, threshold, method, parameters=()):
    """Exclude a box pair by its distance from the parallel and skew clearance cones.

    Multiplication by a unit quaternion preserves the spherical distance.
    The projective angle of the relative rotation from its center is at
    most the sum of the projective angles from each chart center. The sum
    of their sine bounds therefore bounds the relative sine, also when
    the sum of the angles reaches pi/2. Multiplying by the center norm
    bounds the Euclidean distance to the line of any relative quaternion.
    """
    if method != 'clearance' or parameters:
        raise ValueError('The quaternion cone bound tests line clearance')
    left, left_radius = center_radius(first)
    right, right_radius = center_radius(second)
    center = relative_quaternion(left, right)
    a, b, c, d = map(abs, center)
    radius_squared = squared_norm(center) * (left_radius+right_radius)**2
    squared = threshold.square
    if squared is None:
        squared = Q(765366864, 10**9)**2
        if not threshold.violates(squared, 1):
            raise ArithmeticError('The rational cone threshold must be below the octagonal clearance')
    target = squared / 4

    # A parallel relative direction lies in one of the two coordinate
    # planes. Within that plane its foot chord supplies an angular cutoff.
    positive_parallel = b*b + c*c + cone_gap_squared(a, d, target)
    negative_parallel = a*a + d*d + cone_gap_squared(c, b, target)
    if min(positive_parallel, negative_parallel) <= radius_squared:
        return False

    # If d²/(a²+d²) is between lo and hi, a skew pair satisfying the
    # threshold must have b²/(b²+c²) at least target/hi. The two cone
    # distances add in orthogonal planes.
    fraction = d*d / (a*a+d*d) if a or d else Q(0)
    intervals = sorted(skew_intervals(target), key=lambda item: max(item[0]-fraction, fraction-item[1], 0))
    for lo, hi, required in intervals:
        first_gap = max(cone_gap_squared(a, d, lo), cone_gap_squared(d, a, 1-hi))
        second_gap = cone_gap_squared(c, b, required)
        if first_gap + second_gap <= radius_squared:
            return False
    return True
