"""Weighted signed projection exclusions for families of quaternion boxes."""

from functools import lru_cache
from itertools import combinations

from interval import enclosure, midpoint_frame, rotation_error_squared, sqrt_bounds, sqrt_upper
from model import cross, dot, squared_norm


@lru_cache(maxsize=8192)
def projected_pair(first, second):
    left, right = enclosure(first), enclosure(second)
    normal = cross(left[3:], right[3:])
    projection = dot(tuple(a-b for a, b in zip(left[:3], right[:3])), normal)
    length_lower, _ = sqrt_bounds(squared_norm(normal).lo)
    return normal, projection, length_lower


def fixed_sign(threshold, projection, length_lower, sign):
    signed = projection * sign
    return signed.lo >= 0 or threshold.violates(signed.lo**2, length_lower**2)


def verify_projection(boxes, threshold, weights):
    """Validate an upper support sum strictly below the required projection sum."""
    if not isinstance(weights, list) or not weights:
        return False
    seen = set()
    left = 0
    forces = {i: [0, 0, 0] for i in range(-1, len(boxes))}
    frames = (None,) + boxes
    for i, j, sign, weight in weights:
        if (not all(type(x) is int for x in (i, j, sign, weight))
                or not -1 <= i < j < len(boxes) or sign not in (-1, 1) or weight <= 0
                or (i, j) in seen):
            return False
        seen.add((i, j))
        normal, projection, lower = projected_pair(frames[i+1], frames[j+1])
        if not fixed_sign(threshold, projection, lower, sign):
            return False
        left += weight * lower
        for k, component in enumerate(normal):
            force = component * (weight * sign)
            forces[i][k] += force
            forces[j][k] -= force

    right = 0
    for index, force in forces.items():
        if force == [0, 0, 0]:
            continue
        box = frames[index+1]
        norm = sqrt_upper(squared_norm(force).hi)
        cartesian = dot(enclosure(box)[:3], force).hi
        point, _ = midpoint_frame(box)
        ball = dot(point, force).hi + sqrt_upper(rotation_error_squared(box))*norm
        right += min(norm, cartesian, ball)
    return right < 0 or threshold.violates(right**2, left**2)


def suggest_projection(boxes, threshold):
    """Fit nonnegative projection weights and retain an exact contradiction when one exists."""
    import numpy as np
    from scipy.optimize import minimize

    frames = (None,) + boxes
    edges, directions, required = [], [], []
    points = np.array([tuple(map(float, midpoint_frame(box)[0])) for box in frames])
    radii = np.array([float(sqrt_upper(rotation_error_squared(box))) for box in frames])
    for i, j in combinations(range(len(frames)), 2):
        a, b = frames[i], frames[j]
        _, projection, lower = projected_pair(a, b)
        if not lower:
            continue
        sign = 1 if projection.lo + projection.hi >= 0 else -1
        if not fixed_sign(threshold, projection, lower, sign):
            continue
        _, u = midpoint_frame(a)
        _, v = midpoint_frame(b)
        normal = tuple(float(x*sign) for x in cross(u, v))
        edges.append((i-1, j-1, sign))
        column = np.zeros_like(points)
        column[i], column[j] = normal, tuple(-x for x in normal)
        directions.append(column)
        required.append(float(lower))
    if not edges:
        return None

    delta = float(threshold.distance) if threshold.distance is not None else np.sqrt(2-np.sqrt(2))
    forces = np.stack(directions, axis=2)
    target = np.array(required) * delta

    def loss(weights, constrained):
        coefficient = forces @ weights
        norms = np.linalg.norm(coefficient, axis=1)
        envelope = (coefficient*points).sum(axis=1) + radii*norms if constrained else norms
        return float(envelope.sum() - target @ weights)

    start = np.full(len(edges), 1/len(edges))
    for constrained in (True, False):
        fit = minimize(loss, start, args=(constrained,), method='SLSQP', bounds=[(0, 1)]*len(edges),
                       constraints=({'type': 'eq', 'fun': lambda w: float(w.sum()-1)},),
                       options={'ftol': 1e-9, 'maxiter': 120})
        weights = [[*edge, n] for edge, value in zip(edges, fit.x) if (n := round(value*10**6)) > 0]
        if verify_projection(boxes, threshold, weights):
            return {'projection': weights}
    return None
