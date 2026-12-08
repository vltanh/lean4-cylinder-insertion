"""Rational enclosures for the constants used by the six-horizontal-axis cover."""
from fractions import Fraction as F
from math import factorial, isqrt

scale = 10**16


def root_bounds(x):
    lower = F(isqrt(x.numerator * scale**2 // x.denominator), scale)
    return lower, lower + F(1, scale)


def trig_bounds(x, parity):
    # The alternating series has decreasing terms throughout the range used here.
    assert 0 <= x <= 1 and parity in (0, 1)
    terms = [(-1)**j * x**(2*j+parity) / factorial(2*j+parity) for j in range(8)]
    return sum(terms), sum(terms[:-1])


sqrt2lo, sqrt2hi = root_bounds(F(2))
dlo, dhi = root_bounds(2-sqrt2hi)[0], root_bounds(2-sqrt2lo)[1]
chlo, chhi = root_bounds((2+sqrt2lo)/4)[0], root_bounds((2+sqrt2hi)/4)[1]
complement = root_bounds(1-dlo**2)[1]
assert F(153, 200) < dlo and 3*dlo > 2
assert trig_bounds(F("0.39269"), 0)[0] > chhi
assert trig_bounds(F("0.160"), 1)[0] > chhi-dlo
assert chhi-dlo < dlo/2
assert trig_bounds(F("0.919"), 0)[1] < 2*dlo-chhi
assert trig_bounds(F("0.869"), 1)[1] < dlo
assert F("0.919")-F("0.869") < F("0.054")
assert F("0.919")-F("0.39269") < F("0.529")
assert 2*dlo-chhi > 1-dlo
assert dlo-complement > trig_bounds(F("0.122"), 1)[1]
assert 2*dlo-complement > trig_bounds(F("0.39269")+F("0.088"), 0)[1]
print("All angular domain enclosures hold.")
