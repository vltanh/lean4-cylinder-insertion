"""Verify direction inclinations forced by straddled outsiders on the same branch."""
from fractions import Fraction
from check_capacity import first_path_widths, sb

# Minimum inclination, bearing multiplier in hundredths, first possible
# half-width bins for two and three outsiders. None denotes no possible path.
BOUNDS = (
    (30, 91, 416, 620),
    (40, 83, 419, 657),
    (45, 78, 421, 701),
    (46, 76, 422, None),
    (60, 58, 431, None),
    (75, 31, 482, None),
    (77, 27, None, None),
)


def check():
    for inclination, scale, two, three in BOUNDS:
        argument = Fraction(41 * scale, 100)
        # tan(scale*41/100) >= cos(inclination)*tan(41 degrees).
        lower = sb(argument)[0] * sb(49)[0]
        upper = sb(90-inclination)[1] * sb(41)[1] * sb(90-argument)[1]
        if lower < upper:
            raise ValueError(f'Invalid angular multiplier at {inclination} degrees')
        _, _, first = first_path_widths(scale)
        if (first.get(2), first.get(3)) != (two, three):
            raise ValueError(f'Unexpected first width bins at {inclination} degrees')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    check()
    print(f'Verified straddled direction inclinations at {len(BOUNDS)} cutoffs.')
