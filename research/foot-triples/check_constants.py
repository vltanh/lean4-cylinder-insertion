"""Verify the initial box, angular bounds, degree bound and rational triangle."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

D = F(5856, 10000)
c = F(255, 1000)
b = 1 - D / 2
assert b == F(7072, 10000) and D < F(7653, 10000) ** 2
for x, y, z in product((c, b), repeat=3):
    assert 1 + 2*x*y*z - x*x - y*y - z*z > 0
assert D > (1-c)**2
assert (2*(1-c)-D) / (D-(1-c)**2) < F(13, 2)**2

# Radius and angle comparisons use Taylor enclosures at rational arguments.
def cosine_bound(x, degree):
    return sum((-1)**i * x**(2*i) / factorial(2*i) for i in range(degree//2+1))

pi_lower, pi_upper = F(314159, 100000), F(314160, 100000)
assert cosine_bound(F(752, 10)*pi_upper/180, 14) > c
assert c/(1+c) < cosine_bound(72*pi_upper/180, 14)
assert (7*c+1)**2 < 8  # The optimal eight-point Tammes dot exceeds c.

def dot(x, y):
    return sum(u*v for u, v in zip(x, y))

def frame(q):
    a, b, c, d = q
    norm = dot(q, q)
    foot = (a*a+b*b-c*c-d*d, 2*(b*c+a*d), 2*(b*d-a*c))
    direction = (2*(a*c+b*d), 2*(c*d-a*b), a*a-b*b-c*c+d*d)
    return ([F(i, norm) for i in foot], [F(i, norm) for i in direction])

def cross(a, b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))

quaternions = [
    (32385846, 62858229, -32385846, 62858229),
    (32258389, 91491135, -8068481, 22883799),
    (48117356, 58724636, 38012820, 52831456),
]
frames = list(map(frame, quaternions))
target = F(765367, 1000000)
assert (2 - target**2)**2 < 2 and 0 < target < 1
for p, u in frames:
    assert dot(p,p) == dot(u,u) == 1 and dot(p,u) == 0
for (p,u), (q,v) in combinations(frames, 2):
    normal = cross(u,v)
    gap = dot(tuple(a-b for a,b in zip(p,q)), normal)
    assert dot(normal,normal) > 0 and gap*gap > target**2*dot(normal,normal)
    assert dot(p,q) > F(25468, 100000)
assert cosine_bound(F(75246,1000)*pi_lower/180, 16) < F(25468,100000)
print("Initial intervals, 75.2 and 75.246 degree bounds, degree test and control verified.")

# Two same-side projections of a third line past a parallel doublet.
def cos_lower(degrees):
    return cosine_bound(F(degrees) * pi_upper/180, 14)

def cos_upper(degrees):
    return cosine_bound(F(degrees) * pi_lower/180, 16)

s = F(7653, 10000)
m = F(147, 1000)
small, large = F(2419, 10000), F(924, 1000)
assert cos_lower(76) > small and cos_upper(F(45, 2)) < large
assert max(abs(t - m/t) for t in (small,large)) < s and 1-small < s
assert cos_lower(F(163, 2)) > m and cos_upper(82) < m
# The first endpoint arc has half-angle below (82-45)/2 degrees.
assert 2*cos_upper(F(143,2)) < s
assert cos_upper(41) < s and 2*cos_upper(86) < s
print("Parallel-doublet angular bounds verified.")
# The positive-bisector half-disk stays inside the open s-neighborhood.
assert 1-cos_lower(76) < s and 2*cos_upper(F(271,4)) < s
print("Parallel-doublet common hemisphere verified.")
