"""Replay a weighted projection proof around the reference rational packing."""

from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import unittest

from checker import replay_product
from model import ANCHOR, Box, Threshold, chart_coordinates, cross, dot, frame, relative_quaternion


class ProjectionTests(unittest.TestCase):
    def test_reference_projection_certificate(self):
        root = Path(__file__).resolve().parent.parent / 'packing-witness'
        packing = json.loads((root / 'nine.json').read_text())['quaternions']
        dual = json.loads((root / 'dual_weights.json').read_text())
        relative = [relative_quaternion(packing[0], q) for q in packing[1:]]
        radius = Q(1, 10**6)
        boxes = []
        for q in relative:
            chart, coordinates = chart_coordinates(q)
            boxes.append(Box(chart, tuple((max(-1, x-radius), min(1, x+radius)) for x in coordinates)))

        frames = list(map(frame, [ANCHOR, *relative]))
        weights = []
        for (i, j), weight in zip(combinations(range(len(frames)), 2), dual['weights']):
            if not weight:
                continue
            p, u = frames[i]
            r, v = frames[j]
            sign = 1 if dot(tuple(x-y for x, y in zip(p, r)), cross(u, v)) > 0 else -1
            weights.append([i-1, j-1, sign, weight])
        proof = {'projection': weights}
        replay_product(tuple(boxes), Threshold(Q(*dual['clearance'])), proof)
        weights[0][2] = 0
        with self.assertRaises(ValueError):
            replay_product(tuple(boxes), Threshold(Q(*dual['clearance'])), proof)

    def test_satisfied_skew_pair_cannot_prove_a_conflict(self):
        box = Box(0, ((Q(1), Q(1)),) * 3)
        for sign in (-1, 1):
            with self.assertRaises(ValueError):
                replay_product((box,), Threshold(Q(1)), {'projection': [[-1, 0, sign, 1]]})


if __name__ == '__main__':
    unittest.main()
