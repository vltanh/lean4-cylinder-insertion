"""Search a checkpoint candidate for a rational packing and verify the resulting axes."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import lcm, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from checker import load, read_geometry, require
from model import ANCHOR, Threshold, clears, numerators, polynomial_terms


def packing_distance_squared(quaternions):
    frames = list(map(numerators, quaternions))
    values = []
    for first, second in combinations(frames, 2):
        a, b = polynomial_terms(first, second, 'cross')
        if not b:
            a, b = polynomial_terms(first, second, 'chord')
        values.append(Q(a, b))
    return min(values)


def integer_quaternion(coordinates):
    scale = lcm(*(x.denominator for x in coordinates))
    return [int(x * scale) for x in coordinates]


def fit(boxes, starts, seed):
    i, j = np.triu_indices(len(boxes)+1, 1)
    limits = [bounds for box in boxes for bounds in box.intervals]
    bounds = [(float(lo), float(hi)) for lo, hi in limits]
    charts = [box.chart for box in boxes]

    def constraints(values):
        points, clearance_sq = values[:-1].reshape(-1, 3), values[-1]
        q = np.array([(1, 0, 0, 0), *[np.insert(row, index, 1) for row, index in zip(points, charts)]])
        foot, direction, scale = numerators(q.T)
        p, u = np.asarray(foot).T / scale[:, None], np.asarray(direction).T / scale[:, None]
        delta, normal = p[i] - p[j], np.cross(u[i], u[j])
        chord_sq = np.sum(delta**2, axis=1)
        normal_sq = np.sum(normal**2, axis=1)
        triple_sq = np.sum(delta*normal, axis=1)**2
        skew_sq = np.divide(triple_sq, normal_sq, out=chord_sq.copy(), where=normal_sq > 1e-28)
        return np.concatenate((chord_sq - clearance_sq, skew_sq - clearance_sq))

    rng = np.random.default_rng(seed)
    best = None
    for attempt in range(starts):
        samples = [rng.uniform(lo, hi) if attempt else (lo+hi)/2 for lo, hi in bounds]
        initial = np.array(samples + [0.0])
        initial[-1] = max(0.0, np.min(constraints(initial)))
        result = minimize(lambda x: -x[-1], initial, method='SLSQP', bounds=bounds + [(0, 4)],
                          constraints=({'type': 'ineq', 'fun': constraints},),
                          options={'ftol': 1e-11, 'maxiter': 300})
        exact = [max(lo, min(hi, Q(float(value)).limit_denominator(10**10)))
                 for value, (lo, hi) in zip(result.x, limits)]
        quaternions = [ANCHOR, *[box.quaternion(tuple(exact[3*k:3*k+3])) for k, box in enumerate(boxes)]]
        clearance_sq = packing_distance_squared(quaternions)
        if best is None or clearance_sq > best[0]:
            best = clearance_sq, quaternions
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('--starts', type=int, default=5)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    document = load(args.checkpoint)
    threshold, axes, graph, boxes = read_geometry(document, include_boxes=True)
    candidate = document['candidate']
    require(args.starts >= 1 and len(candidate) == axes-1 and len(set(candidate)) == len(candidate)
            and all(key in graph.indices for key in candidate), 'Invalid fit parameters or candidate')
    for a, b in combinations(candidate, 2):
        require(graph.include(graph.indices[a], 1 << graph.indices[b]), 'Checkpoint candidate has a certified conflict')
    squared, quaternions = fit([boxes[key] for key in candidate], args.starts, args.seed)
    meets_run = all(clears(a, b, threshold) for a, b in combinations(quaternions, 2))
    meets_octagon = all(clears(a, b, Threshold(None)) for a, b in combinations(quaternions, 2))
    print(json.dumps({'approximate_clearance': sqrt(float(squared)), 'meets_run': meets_run,
                      'meets_octagon': meets_octagon}))
    if args.output and meets_run:
        lower = threshold.distance if threshold.distance is not None else Q(153, 200)
        if squared == lower**2:
            lower *= Q(999999, 1000000)
        witness = {'quaternions': list(map(integer_quaternion, quaternions)),
                   'clearance': [lower.numerator, lower.denominator]}
        with args.output.open('x') as stream:
            json.dump(witness, stream)


if __name__ == '__main__':
    main()
