"""Exact tensor-product Bernstein enclosures for chart pair polynomials."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, prod

from model import ANCHOR, Box, numerators, polynomial_terms


class Polynomial:
    def __init__(self, variables, terms):
        self.variables = variables
        self.terms = {exponents: value for exponents, value in terms.items() if value}

    def scalar(self, value):
        if isinstance(value, Polynomial):
            return value
        return Polynomial(self.variables, {(0,) * self.variables: value})

    def __add__(self, other):
        terms = defaultdict(int, self.terms)
        for exponents, value in self.scalar(other).terms.items():
            terms[exponents] += value
        return Polynomial(self.variables, terms)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial(self.variables, {exponents: -value for exponents, value in self.terms.items()})

    def __sub__(self, other):
        return self + -self.scalar(other)

    def __rsub__(self, other):
        return self.scalar(other) + -self

    def __mul__(self, other):
        terms = defaultdict(int)
        for a, x in self.terms.items():
            for b, y in self.scalar(other).terms.items():
                terms[tuple(i+j for i, j in zip(a, b))] += x*y
        return Polynomial(self.variables, terms)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if exponent != 2:
            raise ValueError('Only squaring is needed for the chart polynomials')
        return self * self


@lru_cache(maxsize=24)
def symbolic_frames(first_chart, second_chart):
    variables = 3 * sum(chart is not None for chart in (first_chart, second_chart))
    coordinates = tuple(Polynomial(variables, {tuple(int(i == j) for i in range(variables)): 1})
                        for j in range(variables))
    first = ANCHOR if first_chart is None else Box.root(first_chart).quaternion(coordinates[:3])
    second = ANCHOR if second_chart is None else Box.root(second_chart).quaternion(coordinates[-3:])
    return numerators(first), numerators(second)


@lru_cache(maxsize=48)
def fixed_terms(first_chart, second_chart, method):
    return polynomial_terms(*symbolic_frames(first_chart, second_chart), method)


@lru_cache(maxsize=2048)
def power_coefficients(lo, hi, degree, power):
    """Coefficients of x^power in the degree-elevated Bernstein basis on [lo, hi]."""
    local = tuple(lo**(power-i) * (hi-lo)**i * Q(comb(power, i), comb(degree, i))
                  for i in range(power + 1))
    return tuple(sum(local[i] * comb(j, i) for i in range(min(power, j) + 1))
                 for j in range(degree + 1))


def convert(terms, degrees, intervals):
    for axis, (degree, (lo, hi)) in enumerate(zip(degrees, intervals)):
        coefficients = defaultdict(int)
        for exponents, coefficient in terms.items():
            for index, factor in enumerate(power_coefficients(lo, hi, degree, exponents[axis])):
                if factor:
                    key = exponents[:axis] + (index,) + exponents[axis+1:]
                    coefficients[key] += coefficient * factor
        terms = {key: coefficient for key, coefficient in coefficients.items() if coefficient}
    return terms


def excludes(first, second, threshold, method, parameters=(), limit=None):
    """Check strict negativity of every coefficient in a common tensor basis."""
    charts = tuple(box.chart if box is not None else None for box in (first, second))
    intervals = tuple(interval for box in (first, second) if box is not None for interval in box.intervals)
    if not intervals:
        return threshold.violates(*polynomial_terms(numerators(ANCHOR), numerators(ANCHOR),
                                                    method, parameters))
    if method == 'point':
        numerator, denominator = polynomial_terms(*symbolic_frames(*charts), method, parameters)
    elif not parameters:
        numerator, denominator = fixed_terms(*charts, method)
    else:
        raise ValueError('Unexpected polynomial parameters')
    if threshold.distance is not None:
        numerator = numerator - threshold.distance**2 * denominator
        denominator = denominator.scalar(0)
    support = numerator.terms.keys() | denominator.terms.keys()
    if not support:
        return False
    degrees = tuple(max(powers[axis] for powers in support) for axis in range(len(intervals)))
    size = prod(degree + 1 for degree in degrees)
    if limit is not None and size > limit:
        return False
    a = convert(numerator.terms, degrees, intervals)
    b = convert(denominator.terms, degrees, intervals)
    keys = a.keys() | b.keys()
    return len(keys) == size and all(threshold.negative_coefficient(a.get(key, 0), b.get(key, 0))
                                     for key in keys)
