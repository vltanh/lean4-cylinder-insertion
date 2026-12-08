"""Closed rational interval evaluation for geometric incompatibility."""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, lcm

from model import ANCHOR, Box, frame, numerators, polynomial_terms, relative_quaternion, squared_norm


@dataclass(frozen=True)
class Interval:
    lo: object
    hi: object

    @staticmethod
    def of(value):
        return value if isinstance(value, Interval) else Interval(value, value)

    def __add__(self, other):
        other = self.of(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.of(other)

    def __rsub__(self, other):
        return self.of(other) + -self

    def __mul__(self, other):
        other = self.of(other)
        values = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if exponent != 2:
            raise ValueError('Only squaring is needed for the chart polynomials')
        lower = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(lower, max(self.lo**2, self.hi**2))

    def divide_positive(self, denominator):
        return self * Interval(1 / denominator.hi, 1 / denominator.lo)


@lru_cache(maxsize=8192)
def box_quaternion(box):
    if box is None:
        return ANCHOR
    return box.quaternion(tuple(Interval(*limits) for limits in box.intervals))


@lru_cache(maxsize=8192)
def box_numerators(box):
    return numerators(box_quaternion(box))


@lru_cache(maxsize=8192)
def enclosure(box):
    p, u, scale = box_numerators(box)
    return tuple(Interval.of(x).divide_positive(Interval.of(scale)) for x in p + u)


def excludes(first, second, threshold, method, parameters=()):
    """Return true only when every pair in the box product fails the test."""
    a, b = polynomial_terms(box_numerators(first), box_numerators(second), method, parameters)
    return threshold.violates(Interval.of(a).hi, max(0, Interval.of(b).lo))


@lru_cache(maxsize=8192)
def integral_quaternion(box):
    """Scale a rational box quaternion by a common positive integer."""
    if box is None:
        return 1, 0, 0, 0
    scale = lcm(*(Q(x).denominator for bounds in box.intervals for x in bounds))
    entries = tuple(Interval(*(int(x * scale) for x in bounds)) for bounds in box.intervals)
    return entries[:box.chart] + (scale,) + entries[box.chart:]


@lru_cache(maxsize=8192)
def relative_squares(first, second):
    right = integral_quaternion(second)
    q = right if first is None else relative_quaternion(integral_quaternion(first), right)
    return tuple(Interval.of(x)**2 for x in q)


def ratio_upper(numerator, complement):
    """Bound n/(n+c) wherever the denominator is positive."""
    return (0, 1) if numerator == 0 else (numerator, numerator + complement)


def excludes_relative(first, second, threshold, method, parameters=()):
    """Bound distances after rotating the first frame to the anchor.

    For the relative quaternion (a,b,c,d), the squared chord is
    4(b²+d²)/(a²+b²+c²+d²). The squared skew distance factors as
    4 [b²/(b²+c²)] [d²/(a²+d²)]. Each ratio is monotone in the numerator
    coordinate squares and antitone in the complementary squares.
    """
    if parameters or method not in ('chord', 'cross', 'clearance', 'skew'):
        raise ValueError('Invalid relative-frame test')
    a, b, c, d = relative_squares(first, second)
    if method == 'chord':
        n, s = ratio_upper(b.hi+d.hi, a.lo+c.lo)
        return threshold.violates(4*n, s)
    if method == 'cross':
        if b.lo+c.lo == 0 or a.lo+d.lo == 0:
            return False
    if method == 'clearance':
        # If b=c=0 or a=d=0, the directions are parallel and the remaining
        # pair of relative coordinates determines the exact foot chord.
        if b.lo+c.lo == 0:
            n, s = ratio_upper(d.hi, a.lo)
            if not threshold.violates(4*n, s):
                return False
        if a.lo+d.lo == 0:
            n, s = ratio_upper(b.hi, c.lo)
            if not threshold.violates(4*n, s):
                return False
    n, s = ratio_upper(b.hi, c.lo)
    m, t = ratio_upper(d.hi, a.lo)
    return threshold.violates(4*n*m, s*t)


@lru_cache(maxsize=8192)
def clip_to_anchor(box, threshold, steps):
    """Keep a closed subbox containing every rotation that clears the anchor."""
    return clip_against(box, (None,), threshold, steps)


def clip_against(box, others, threshold, steps):
    """Keep a closed subbox containing every rotation that can clear each other box."""
    if type(steps) is not int or steps < 1:
        raise ValueError('Clipping requires a positive integer step count')
    bounds = list(box.intervals)
    for axis in range(len(bounds)):
        # Use a directed coordinate so that the search tests a prefix
        # from the outside face on both sides of the chart interval.
        for sign in (1, -1):
            lo, hi = bounds[axis] if sign == 1 else (-bounds[axis][1], -bounds[axis][0])
            keep, stop = lo, hi
            for _ in range(steps):
                middle = (keep + stop) / 2
                limits = (lo, middle) if sign == 1 else (-middle, -lo)
                slab = Box(box.chart, tuple(bounds[:axis] + [limits] + bounds[axis+1:]))
                if any(excludes_relative(other, slab, threshold, 'chord')
                       or excludes_relative(other, slab, threshold, 'clearance') for other in others):
                    keep = middle
                else:
                    stop = middle
            bounds[axis] = (keep, hi) if sign == 1 else (-hi, -keep)
    return Box(box.chart, tuple(bounds))


def clip_product(boxes, threshold, steps):
    """Propagate pair conflicts across a product by clipping one box at a time."""
    clipped = list(boxes)
    for i, box in enumerate(clipped):
        others = (None, *clipped[:i], *clipped[i+1:])
        clipped[i] = clip_against(box, others, threshold, steps)
    return tuple(clipped)


def excludes_cartesian(first, second, threshold, method, parameters=()):
    """Enclose a fixed pair of points using intervals for the normalized frame coordinates."""
    if method == 'chord' and not parameters:
        a, b = 0, 0
    elif method == 'point' and len(parameters) == 2:
        a, b = parameters
    else:
        raise ValueError('Invalid Cartesian test')
    left, right = enclosure(first), enclosure(second)
    distance_squared = squared_norm(left[i] - right[i] + a*left[i+3] - b*right[i+3]
                                    for i in range(3))
    return threshold.violates(distance_squared.hi, 1)


def sqrt_bounds(value):
    scale = 1 << 20
    value = Q(value) * scale**2
    floor = isqrt(value.numerator // value.denominator)
    ceil = floor if floor**2 == value else floor + 1
    return Q(floor, scale), Q(ceil, scale)


def sqrt_upper(value):
    return sqrt_bounds(value)[1]


@lru_cache(maxsize=8192)
def midpoint_frame(box):
    return frame(ANCHOR if box is None else box.center())


@lru_cache(maxsize=8192)
def rotation_error_squared(box, diameter=False):
    """Bound squared displacement of a unit vector under rotations in a chart.

    The displacement is at most 2 sin(theta/2), where theta is the relative
    rotation angle. For quaternions q and r, sin(theta/2) is the length of
    the component of q perpendicular to r divided by ||q||. The numerator
    is at most ||q-r||. Use the chart radius for a midpoint comparison or
    the chart diameter for an arbitrary pair in the same box.
    """
    if box is None:
        return Q(0)
    widths_squared = sum((hi - lo)**2 for lo, hi in box.intervals)
    return (4 if diameter else 1) * widths_squared / Interval.of(box_numerators(box)[2]).lo


def excludes_diameter(box, threshold):
    return threshold.violates(rotation_error_squared(box, diameter=True), 1)


def excludes_ball(first, second, threshold, method, parameters=()):
    """Compare midpoint distance plus rotation errors to the required clearance."""
    if method == 'chord' and not parameters:
        a, b = 0, 0
    elif method == 'point' and len(parameters) == 2:
        a, b = parameters
    else:
        raise ValueError('Invalid ball test')
    p, u = midpoint_frame(first)
    q, v = midpoint_frame(second)
    midpoint = sqrt_upper(squared_norm(x-y+a*r-b*s for x, y, r, s in zip(p, q, u, v)))
    radius_first = sqrt_upper((1 + a*a) * rotation_error_squared(first))
    radius_second = sqrt_upper((1 + b*b) * rotation_error_squared(second))
    return threshold.violates((midpoint + radius_first + radius_second)**2, 1)
