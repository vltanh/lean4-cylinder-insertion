"""Check the relative-quaternion cone bound across parallel and skew loci."""

from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import unittest

from checker import replay_pair
from cone import excludes_cones
from model import ANCHOR, Box, Threshold, chart_coordinates, clears


def point_box(quaternion):
    chart, coordinates = chart_coordinates(quaternion)
    return Box(chart, tuple((x, x) for x in coordinates))


class ConeTests(unittest.TestCase):
    def test_parallel_equality_and_near_parallel_failure(self):
        opposite = point_box((0, 0, 0, 1))
        self.assertFalse(excludes_cones(None, opposite, Threshold(Q(2)), 'clearance'))
        close = point_box((1, 0, 0, Q(1, 16)))
        replay_pair(None, close, Threshold(None), {'test': 'clearance', 'bound': 'cone'})

    def test_boxes_containing_a_feasible_near_parallel_pair(self):
        epsilon, width = Q(1, 1000), Q(1, 100000)
        box = Box(3, ((-width, width), (epsilon-width, epsilon+width), (-width, width)))
        threshold = Threshold(None)
        self.assertTrue(clears(ANCHOR, box.center(), threshold))
        self.assertFalse(excludes_cones(None, box, threshold, 'clearance'))

    def test_rational_packing_retained(self):
        source = Path(__file__).resolve().parent.parent / 'packing-witness' / 'nine-refined.json'
        packing = json.loads(source.read_text())
        threshold = Threshold(Q(*packing['clearance']))
        for first, second in combinations(map(point_box, packing['quaternions']), 2):
            self.assertFalse(excludes_cones(first, second, threshold, 'clearance'))


if __name__ == '__main__':
    unittest.main()
