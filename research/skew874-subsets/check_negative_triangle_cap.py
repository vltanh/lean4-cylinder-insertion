"""Exact angle comparisons for the oriented slope-cap exclusion."""
from fractions import Fraction as F
from math import factorial

# Classical rational enclosures for pi.
pi_low = F(3141592653589793,10**15)
pi_high = F(3141592653589794,10**15)
delta = F(7653,10000) - 4*F(1,100)**2

def sin_upper(angle):
    x = angle*pi_high/180
    assert 0 <= x < 2
    return sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(5))

def cos_upper(angle):
    x = angle*pi_low/180
    assert 0 <= x < 2
    return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(5))

def verify():
    smallest = F(4496,100)
    largest = 360-7*smallest
    assert largest == F(4528,100)
    assert 2*sin_upper(smallest/2) < delta
    assert 2*sin_upper(largest/2)*cos_upper(F(7)) < delta
    assert 2*cos_upper(F(68)) < delta
    drift = 7*(45-smallest)
    assert drift == F(28,100)
    assert drift+7 < 8
    assert 3*F(45,2)+8+drift < 90
    assert 45-2*8 > 0 and 3*45+2*8 < 180
    assert 90-68-drift-8 > 0 and 90+68+drift+8 < 180
    assert F(135,2)+8 < F(225,2)-8
    assert F(45,2)-8+360 > F(675,2)+8
    assert F(495,2)-8 > F(405,2)+8
    # Constants in the stronger projective-cap calculation.
    projective_delta = F(7653,10000) - 4*F(1,29)**2
    gap = F(447,10)
    drift = 7*(45-gap)
    assert drift == F(21,10)
    assert 2*sin_upper(gap/2) < projective_delta
    for steps, aperture in enumerate((20,61,68,70), 1):
        central = min(F(180), 45*steps+drift)
        chord = 2 if central == 180 else 2*sin_upper(central/2)
        assert chord*cos_upper(aperture-drift) < projective_delta
    print('Verified the oriented and projective cap angle bounds.')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    verify()
