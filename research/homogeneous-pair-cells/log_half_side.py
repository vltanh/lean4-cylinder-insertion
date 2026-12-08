"""Rational supporting lines for the negative logarithm of sine, in degrees."""
from fractions import Fraction as F
from functools import cache
from math import ceil, floor

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'reflected-doublet-cells'))
from split_graph import sb

SCALE = 10**6
KNOTS = (1, 4, 10, 20, 35, 50, 70, 90, 110, 130, 145, 160, 170, 176, 179)


def down(x):
    return F(floor(x * SCALE), SCALE)


def up(x):
    return F(ceil(x * SCALE), SCALE)


def log_unit(x):
    """Enclose ln(x) for 1 <= x <= 2 by the atanh series."""
    t = (x - 1) / (x + 1)
    power, total = t, F(0)
    for j in range(10):
        total += 2 * power / (2 * j + 1)
        power *= t * t
    return total, total + 2 * power / (21 * (1 - t*t))


LOG2_LO, LOG2_HI = log_unit(F(2))


@cache
def trig(x):
    if x == 90:
        return F(1), F(1)
    lo, hi = sb(x)
    return F(floor(10**12 * lo), 10**12), min(F(1), F(ceil(10**12 * hi), 10**12))


def negative_log(x):
    if not 0 < x <= 1:
        raise ValueError('Log argument lies outside (0,1]')
    power = 0
    while x < 1:
        x *= 2
        power += 1
    lo, hi = log_unit(x)
    return power * LOG2_LO - hi, power * LOG2_HI - lo


@cache
def value(x):
    lo, hi = trig(min(x, 180-x))
    return down(negative_log(hi)[0]), up(negative_log(lo)[1])


@cache
def tangent(x):
    acute = min(x, 180-x)
    sl, sh = trig(acute)
    cl, ch = trig(90-acute)
    dl = -F(355, 113) * ch / (180 * sl)
    du = -F(314159, 100000) * cl / (180 * sh)
    if x > 90:
        dl, du = -du, -dl
    slope = down((dl + du) / 2)
    # The domain diameter bounds the cost of rounding the derivative.
    offset = value(x)[0] - slope * x - 180 * max(abs(slope-dl), abs(slope-du))
    return slope, down(offset)


@cache
def secant(left, right):
    a, b = value(left)[1], value(right)[1]
    slope = (b-a) / (right-left)
    rounded = up(slope)
    return rounded, up(a-slope*left + 180*abs(slope-rounded))


def number(x):
    x = F(x)
    if x < 0:
        return '(- ' + number(-x) + ')'
    return str(x.numerator) if x.denominator == 1 else f'(/ {x.numerator} {x.denominator})'
