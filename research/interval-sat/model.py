"""Exact quaternion charts and denominator-cleared clearance comparisons."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cached_property


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w - z*v, z*u - x*w, x*v - y*u


def squared_norm(vector):
    return sum(x**2 for x in vector)


def numerators(quaternion):
    """Return the foot and direction numerator columns and their common denominator."""
    a, b, c, d = quaternion
    aa, bb, cc, dd = a**2, b**2, c**2, d**2
    foot = 2*(b*c - a*d), aa - bb + cc - dd, 2*(c*d + a*b)
    direction = 2*(b*d + a*c), 2*(c*d - a*b), aa - bb - cc + dd
    return foot, direction, aa + bb + cc + dd


def transverse(quaternion):
    """Return the first rotation numerator column, proportional to p cross u."""
    a, b, c, d = quaternion
    return a**2+b**2-c**2-d**2, 2*(b*c+a*d), 2*(b*d-a*c)


def relative_quaternion(first, second):
    """Represent the second rotation in the coordinates of the first rotation."""
    a, b, c, d = first
    w, x, y, z = second
    return (a*w + b*x + c*y + d*z, a*x - b*w - c*z + d*y,
            a*y + b*z - c*w - d*x, a*z - b*y + c*x - d*w)


def reverse_direction(quaternion):
    """Compose with the half-turn about e_y, preserving the foot and reversing the direction."""
    a, b, c, d = quaternion
    return -c, -d, a, b


def frame(quaternion):
    p, u, scale = numerators(tuple(map(Q, quaternion)))
    if scale <= 0:
        raise ValueError('A frame requires a nonzero quaternion')
    return tuple(x / scale for x in p), tuple(x / scale for x in u)


def chart_coordinates(quaternion):
    """Return one chart and coordinates representing the same rotation."""
    q = tuple(map(Q, quaternion))
    i = max(range(4), key=lambda j: abs(q[j]))
    if not q[i]:
        raise ValueError('A chart requires a nonzero quaternion')
    return i, tuple(q[j] / q[i] for j in range(4) if j != i)


@dataclass(frozen=True)
class Box:
    chart: int
    intervals: tuple

    @cached_property
    def _hash(self):
        return hash((self.chart, self.intervals))

    def __hash__(self):
        return self._hash

    @classmethod
    def root(cls, chart):
        if type(chart) is not int or not 0 <= chart < 4:
            raise ValueError('Invalid quaternion chart')
        return cls(chart, ((Q(-1), Q(1)),) * 3)

    def quaternion(self, coordinates):
        return coordinates[:self.chart] + (Q(1),) + coordinates[self.chart:]

    def center(self):
        return self.quaternion(tuple((lo + hi) / 2 for lo, hi in self.intervals))

    def reflected(self, x, z):
        """Transform the box by the diagonal isometry diag(x, 1, z), for signs x and z."""
        signs = (1, z, x*z, x)
        # Renormalize the fixed chart entry to +1.
        coordinate_signs = (signs[i]*signs[self.chart] for i in range(4) if i != self.chart)
        return Box(self.chart, tuple((lo, hi) if sign > 0 else (-hi, -lo)
                                    for (lo, hi), sign in zip(self.intervals, coordinate_signs)))

    def children(self, axis):
        if type(axis) is not int or not 0 <= axis < 3:
            raise ValueError('Invalid split axis')
        lo, hi = self.intervals[axis]
        midpoint = (lo + hi) / 2
        return tuple(Box(self.chart, self.intervals[:axis] + (part,) + self.intervals[axis+1:])
                     for part in ((lo, midpoint), (midpoint, hi)))


ANCHOR = (Q(1), Q(0), Q(0), Q(0))


@dataclass(frozen=True)
class Threshold:
    """A rational clearance or the exact octagonal clearance when `distance` is None."""
    distance: Q | None

    def __post_init__(self):
        if self.distance is not None and (
            type(self.distance) not in (int, Q) or not 0 < self.distance <= 2
        ):
            raise ValueError('A clearance must be rational, positive, and at most two')

    @cached_property
    def square(self):
        return None if self.distance is None else Q(self.distance)**2

    def violates(self, numerator, denominator):
        """Test numerator < denominator times the squared threshold exactly."""
        if denominator < 0:
            raise ValueError('The clearance comparison requires a nonnegative denominator')
        return self.negative_coefficient(numerator, denominator)

    def negative_coefficient(self, numerator, denominator):
        """Test the sign of a coefficient of numerator minus squared threshold times denominator."""
        if self.square is not None:
            return numerator * self.square.denominator < denominator * self.square.numerator
        difference = 2 * denominator - numerator
        if denominator >= 0:
            return difference > 0 and difference**2 > 2 * denominator**2
        return difference >= 0 or difference**2 < 2 * denominator**2


def polynomial_terms(first, second, method, parameters=()):
    """Return the numerator terms on each side of the chosen clearance inequality."""
    p, u, s = first
    q, v, t = second
    feet = tuple(x * t - y * s for x, y in zip(p, q))
    scale_squared = (s * t)**2
    if method == 'chord' and not parameters:
        return squared_norm(feet), scale_squared
    if method == 'point' and len(parameters) == 2:
        a, b = parameters
        return squared_norm(x + y*(t*a) - z*(s*b) for x, y, z in zip(feet, u, v)), scale_squared
    if method == 'cross' and not parameters:
        normal = cross(u, v)
        return dot(feet, normal)**2, scale_squared * squared_norm(normal)
    raise ValueError('Invalid pair test or line parameters')


def reduced_terms(first, second, method, parameters=()):
    """Use orthonormality to cancel positive factors of the chart denominators."""
    p, u, s = numerators(first)
    q, v, t = numerators(second)
    if method == 'cross' and not parameters:
        normal = cross(u, v)
        return (dot(transverse(first), v) + dot(transverse(second), u))**2, squared_norm(normal)
    if method == 'chord' and not parameters:
        a, b = 0, 0
    elif method == 'point' and len(parameters) == 2:
        a, b = parameters
    else:
        raise ValueError('Invalid reduced pair test')
    left, right = tuple(x + y*a for x, y in zip(p, u)), tuple(x + y*b for x, y in zip(q, v))
    scale = s * t
    # ||p+a*u||²=1+a² and ||q+b*v||²=1+b².
    return scale*(2 + a*a + b*b) - 2*dot(left, right), scale


def closest_parameters(first, second):
    """Choose one closest point on each exact axis, including for parallel axes."""
    p, u = frame(first)
    q, v = frame(second)
    feet = tuple(x-y for x, y in zip(p, q))
    c, a, b = dot(u, v), dot(feet, u), dot(feet, v)
    determinant = 1 - c*c
    if not determinant:
        return Q(0), Q(0)
    return (c*b-a)/determinant, (b-c*a)/determinant


def clears(first, second, threshold):
    """Exact pair decision for concrete tangent axes."""
    a, b = numerators(tuple(map(Q, first))), numerators(tuple(map(Q, second)))
    if a[2] <= 0 or b[2] <= 0:
        raise ValueError('A frame requires a nonzero quaternion')
    return all(not threshold.violates(*polynomial_terms(a, b, method)) for method in ('chord', 'cross'))
