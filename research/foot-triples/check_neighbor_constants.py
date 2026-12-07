"""Exact corner and bearing inequalities used in the sixty-degree theorem."""
from fractions import Fraction as F
from itertools import product

D = F(366, 625)
upper = 1 - D / 2
assert upper == F(442, 625)
for a, b, c in product((F(3, 20), upper), (F(1, 2), upper), (F(1, 2), upper)):
    assert 1 + 2*a*b*c - a*a - b*b - c*c > 0
squared_projection = (1-D) / F(3, 4)
assert squared_projection == F(1036, 1875)
arc_cosine = 1 - 2*squared_projection
opposite_cosine = (F(3, 20) - F(1, 4)) / F(3, 4)
assert arc_cosine == F(-197, 1875) > opposite_cosine == F(-2, 15)
print('Verified Gram determinant and bearing aperture bounds')
