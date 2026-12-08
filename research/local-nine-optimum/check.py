"""Verify an isolated strict local optimum using outward integer intervals."""
import json
from itertools import combinations
from pathlib import Path
import numpy as np
from critical import layout, distance, system

UNIT = 1 << 180


class Interval:
    """Closed intervals with endpoints in units of 2^-180."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def rational(numerator, denominator):
        assert denominator > 0
        return Interval((numerator * UNIT) // denominator, -((-numerator * UNIT) // denominator))

    @staticmethod
    def lift(value):
        return value if isinstance(value, Interval) else Interval(value * UNIT, value * UNIT)

    def __add__(self, other):
        b = self.lift(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = self.lift(other)
        products = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        return Interval(min(products) // UNIT, -((-max(products)) // UNIT))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo * self.hi > 0
        return Interval(UNIT**2 // self.hi, -((-UNIT**2) // self.lo))

    def __truediv__(self, other):
        return self * self.lift(other).inv()

    def __rtruediv__(self, other):
        return self.inv() * other

    def mag(self):
        return max(-self.lo, self.hi)

    def mid(self):
        return (self.lo + self.hi) / (2 * UNIT)


def matmul(left, right):
    columns = list(zip(*right))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in left]


def positive_definite(matrix):
    # Each step encloses the exact Schur complement of its positive pivot.
    a = [row.copy() for row in matrix]
    for i in range(len(a)):
        assert a[i][i].lo > 0, ("nonpositive pivot", i)
        inverse_pivot = a[i][i].inv()
        for j in range(i + 1, len(a)):
            factor = a[j][i] * inverse_pivot
            for k in range(j, len(a)):
                a[k][j] = a[j][k] = a[j][k] - factor * a[i][k]


def verify_local_maximum(center, root_box, chart, edges):
    # Uniform strict concavity of the penalized energy on the larger pose box.
    radius = UNIT >> 26
    poses = [Interval(v.lo - radius, v.hi + radius) for v in center[:24]]
    curvature = [[Interval(0, 0) for _ in range(24)] for _ in range(24)]
    for (i, j), weight in zip(edges, root_box[25:]):
        indices, pair = distance(poses, chart, i, j)
        excess = pair.v - root_box[24]
        assert excess.hi < 2 * weight.lo
        for a, k in enumerate(indices):
            for b, l in enumerate(indices):
                curvature[k][l] += (pair.g[a] * pair.g[b]
                                    - (weight - excess) * pair.h[a][b])

    # Bound the operator norm of the symmetric difference from its midpoint
    # by the maximum absolute row sum, then certify the midpoint's spectral gap.
    entries = [[(v.lo + v.hi) // 2 for v in row] for row in curvature]
    assert all(entries[i][j] == entries[j][i] for i in range(24) for j in range(i))
    error = max(sum((v.hi - v.lo + 1) // 2 for v in row) for row in curvature)
    lower = [[Interval(x, x) for x in row] for row in entries]
    for i, row in enumerate(lower):
        row[i] -= Interval(error, error)
    positive_definite(lower)


def isolate_root(center, chart, edges, radius_bits):
    # Enclose the exact decimal center and the closed ball about it.
    radius = UNIT >> radius_bits
    box = [Interval(x.lo - radius, x.hi + radius) for x in center]
    residual, derivative_at_center = system(center, chart, edges)
    _, derivative_on_box = system(box, chart, edges)

    # The integer tests validate the proposed dyadic inverse on the entire box.
    midpoint = [[Interval.lift(x).mid() for x in row] for row in derivative_at_center]
    proposal = np.linalg.inv(midpoint)
    preconditioner = [[Interval.rational(round(float(x) * 2**40), 2**40) for x in row]
                      for row in proposal]
    product = matmul(preconditioner, derivative_on_box)
    contraction = max(sum((int(i == j) - x).mag() for j, x in enumerate(row))
                      for i, row in enumerate(product))
    shift = max(row[0].mag() for row in matmul(preconditioner, [[x] for x in residual]))
    assert contraction * 100 < UNIT and shift * 10 < radius
    return box


def check():
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    data = json.loads(Path(__file__).with_name("center.json").read_text())
    pivots = data["pivots"]
    edges = [tuple(e) for e in data["contacts"]]
    all_edges = set(combinations(range(9), 2))
    assert len(pivots) == 9 and all(0 <= i < 4 for i in pivots)
    assert len(set(edges)) == len(edges) == 21 and set(edges) <= all_edges
    chart = layout(pivots)
    center = [Interval.rational(v, data["scale"]) for v in data["center"]]
    assert len(center) == 46

    box = isolate_root(center, chart, edges, 76)
    clearance_squared = box[24]
    for i, j in all_edges - set(edges):
        _, pair = distance(box, chart, i, j)
        assert pair.v.lo > clearance_squared.hi
    assert all(w.lo > 0 for w in box[25:])
    verify_local_maximum(center, box, chart, edges)

    den = 10**15
    low, high = 759276792179308, 759276792179309
    assert low**2 * UNIT < clearance_squared.lo * den**2
    assert clearance_squared.hi * den**2 < high**2 * UNIT
    print("Verified 21 contacts, positive weights, contraction, and strict local maximality.")
    print("Normalized clearance is in (0.759276792179308, 0.759276792179309).")


if __name__ == "__main__":
    check()
