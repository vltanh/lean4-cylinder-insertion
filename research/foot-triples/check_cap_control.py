"""Exact positive control for the cap bound, using rational rotation matrices."""
from fractions import Fraction
from itertools import combinations


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[(i+1) % 3]*b[(i+2) % 3] - a[(i+2) % 3]*b[(i+1) % 3] for i in range(3))


def frame(quaternion):
    """Return the foot and axis as the first and third rotation columns."""
    a, b, c, d = quaternion
    norm = dot(quaternion, quaternion)
    p = (a*a+b*b-c*c-d*d, 2*(b*c+a*d), 2*(b*d-a*c))
    u = (2*(a*c+b*d), 2*(c*d-a*b), a*a-b*b-c*c+d*d)
    return tuple(Fraction(x, norm) for x in p), tuple(Fraction(x, norm) for x in u)


pole = (50266817, 41405556, 75886936)
quaternions = (
    (24000998, 66512797, -24000998, 66512797),
    (31721597, 92723439, -6442227, 18830875),
    (33884418, 82528721, 36931027, 26018371),
)
frames = [frame(q) for q in quaternions]
height = Fraction(7588693, 10000000)
clearance = Fraction(765367, 1000000)
assert 0 < clearance < 1 and (2-clearance**2)**2 < 2
for p, u in frames:
    assert dot(p, p) == dot(u, u) == 1 and dot(p, u) == 0
    axial = dot(p, pole)
    assert axial > 0 and axial**2 > height**2 * dot(pole, pole)
for (p, u), (q, v) in combinations(frames, 2):
    n = cross(u, v)
    displacement = tuple(x-y for x, y in zip(p, q))
    assert dot(displacement, n)**2 > clearance**2 * dot(n, n) > 0
print("Verified all three strict pair clearances and strict cap-height bounds.")
