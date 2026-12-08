"""Coarse cone apertures for the projective slope 1/20 exclusion."""
from fractions import Fraction as F
from check_negative_triangle_cap import sin_upper, cos_upper

if not __debug__:
    raise SystemExit('Run with assertions enabled.')
gap = F(4437, 100)
drift = 7*(45-gap)
delta = F(7653,10000)-4*F(1,20)**2
assert drift == F(441,100) and delta == F(7553,10000)
assert 2*sin_upper(gap/2) < delta
for steps, aperture in enumerate((30,64,71,73), 1):
    central = min(F(180), 45*steps+drift)
    chord = 2 if central == 180 else 2*sin_upper(central/2)
    assert chord*cos_upper(aperture-drift) < delta
print('Verified the slope 1/20 coarse cone constants.')
