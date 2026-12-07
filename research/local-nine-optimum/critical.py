"""Contact distances, gradients and Hessians in eight local rotation charts."""


class Jet:
    """Value and first two derivatives in the coordinates of one pair of frames."""

    def __init__(self, value, gradient, hessian):
        self.v = value
        self.g = gradient
        self.h = hessian

    @classmethod
    def variable(cls, value, size, index):
        gradient = [int(k == index) for k in range(size)]
        return cls(value, gradient, [[0] * size for _ in range(size)])

    def __add__(self, other):
        gradient = [a + b for a, b in zip(self.g, other.g)]
        hessian = [[a + b for a, b in zip(row, other_row)]
                   for row, other_row in zip(self.h, other.h)]
        return Jet(self.v + other.v, gradient, hessian)

    def __neg__(self):
        return Jet(-self.v, [-d for d in self.g], [[-d for d in row] for row in self.h])

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        gradient = [a * other.v + self.v * b for a, b in zip(self.g, other.g)]
        hessian = [[a * other.v + self.v * b + self.g[i] * other.g[j] + self.g[j] * other.g[i]
                    for j, (a, b) in enumerate(zip(row, other_row))]
                   for i, (row, other_row) in enumerate(zip(self.h, other.h))]
        return Jet(self.v * other.v, gradient, hessian)

    def reciprocal(self):
        r = 1 / self.v
        gradient = [-d * r * r for d in self.g]
        hessian = [[(2 * self.g[i] * self.g[j] * r - d) * r * r
                    for j, d in enumerate(row)] for i, row in enumerate(self.h)]
        return Jet(r, gradient, hessian)


def layout(pivots):
    # Frame zero is fixed. Each of the other eight frames has one component fixed at 1.
    variables = iter(range(24))
    return [[None if i == 0 or j == pivot else next(variables) for j in range(4)]
            for i, pivot in enumerate(pivots)]


def distance(poses, chart, i, j):
    indices = [k for line in (i, j) for k in chart[line] if k is not None]
    size = len(indices)

    def frame(line):
        result = []
        for component, index in enumerate(chart[line]):
            if index is None:
                # The fixed quaternion is (1, 0, 1, 0).
                value = int(line != 0 or component in (0, 2))
                result.append(Jet.variable(value, size, None))
            else:
                result.append(Jet.variable(poses[index], size, indices.index(index)))
        return result

    a, b, c, d = frame(i)
    e, f, g, h = frame(j)
    # Relative quaternion conjugate(left) * right.
    w = a * e + b * f + c * g + d * h
    x = a * f - b * e - c * h + d * g
    y = a * g + b * h - c * e - d * f
    z = a * h - b * g + c * f - d * e
    ww, xx, yy, zz = w * w, x * x, y * y, z * z
    quarter = (xx * zz) * ((xx + yy) * (ww + zz)).reciprocal()
    return indices, quarter + quarter + quarter + quarter


def system(point, chart, edges):
    count = len(point)
    contacts = len(edges)
    clearance_squared = point[24]
    weights = point[25:]
    residual = [0] * count
    derivative = [[0] * count for _ in range(count)]
    for edge, (i, j) in enumerate(edges):
        indices, pair = distance(point, chart, i, j)
        residual[edge] = pair.v - clearance_squared
        derivative[edge][24] = -1
        for a, k in enumerate(indices):
            derivative[edge][k] = pair.g[a]
            residual[contacts + k] += weights[edge] * pair.g[a]
            derivative[contacts + k][25 + edge] = pair.g[a]
            for b, l in enumerate(indices):
                derivative[contacts + k][l] += weights[edge] * pair.h[a][b]
    residual[-1] = sum(weights) - 1
    derivative[-1][25:] = [1] * contacts
    return residual, derivative
