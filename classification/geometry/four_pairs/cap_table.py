"""Print rigorous integer upper bounds for 10**6*cos(w*pi/360), w=0,...,360."""
from fractions import Fraction
from math import ceil, factorial

pi_lower = Fraction(314159,100000)
bounds = []
for degrees in range(361):
    x = degrees*pi_lower/360
    upper = sum((-1)**k * x**(2*k) / factorial(2*k) for k in range(9))
    bounds.append(ceil(1_000_000*upper))
print('constexpr int cap_cos[] = {' + ','.join(map(str,bounds)) + '};')
