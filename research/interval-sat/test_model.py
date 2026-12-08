"""Exact geometric regression fixtures for the interval search."""

from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import unittest

import bernstein
import interval
from model import (ANCHOR, Box, Threshold, chart_coordinates, clears, closest_parameters, dot, frame,
                   numerators, polynomial_terms, reduced_terms, relative_quaternion, reverse_direction)


def point(quaternion):
    chart, coordinates = chart_coordinates(quaternion)
    return Box(chart, tuple((x, x) for x in coordinates))


class GeometryTests(unittest.TestCase):
    def test_chart_coverage_of_rational_samples(self):
        for quaternion in ((-6, 4, 6, 5), (2, -8, 1, 3), (5, 4, 8, -7), (1, 3, -1, -3), (0, 0, 0, -1)):
            chart, coordinates = chart_coordinates(quaternion)
            self.assertTrue(all(-1 <= x <= 1 for x in coordinates))
            p, u = frame(quaternion)
            self.assertEqual(frame(Box.root(chart).quaternion(coordinates)), (p, u))
            self.assertEqual((dot(p, p), dot(u, u), dot(p, u)), (1, 1, 0))

    def test_parallel_and_equality(self):
        for q in ((0, 0, 0, 1), (0, 1, 0, 0)):
            self.assertTrue(clears(ANCHOR, q, Threshold(Q(2))))
            self.assertFalse(interval.excludes(None, point(q), Threshold(Q(2)), 'chord'))
            self.assertFalse(interval.excludes(None, point(q), Threshold(Q(2)), 'cross'))
            self.assertFalse(bernstein.excludes(None, point(q), Threshold(Q(2)), 'chord'))

    def test_reversed_chart_coordinates(self):
        a, b, c = Q(1, 4), Q(-2, 3), Q(5, 6)
        for chart, mapped in ((2, (c, -a, -b)), (3, (c, -a, -b))):
            q = Box.root(chart).quaternion((a, b, c))
            r = Box.root(chart-2).quaternion(mapped)
            p, u = frame(q)
            self.assertEqual(tuple(-x for x in reverse_direction(q)), r)
            self.assertEqual(frame(r), (p, tuple(-x for x in u)))

    def test_independent_skew_distance(self):
        # The second axis has foot e_z and direction e_x. The common normal
        # is e_y and the planes y=1 and y=0 are one unit apart.
        q = (1, 1, 1, 1)
        self.assertEqual(frame(q), ((0, 0, 1), (1, 0, 0)))
        self.assertEqual(closest_parameters(ANCHOR, q), (1, 0))
        self.assertTrue(clears(ANCHOR, q, Threshold(Q(1))))
        self.assertFalse(clears(ANCHOR, q, Threshold(Q(1001, 1000))))

    def test_near_parallel_intersection(self):
        # Both axes lie in the yz-plane, and the second has a nonzero y
        # direction component. They intersect although their feet are far apart.
        q = (1, 10**9, 0, 0)
        threshold = Threshold(None)
        box = point(q)
        self.assertFalse(clears(ANCHOR, q, threshold))
        self.assertFalse(interval.excludes(None, box, threshold, 'chord'))
        self.assertTrue(interval.excludes(None, box, threshold, 'cross'))
        self.assertTrue(interval.excludes_relative(None, box, threshold, 'cross'))
        self.assertTrue(bernstein.excludes(None, box, threshold, 'cross'))
        self.assertTrue(interval.excludes(None, box, threshold, 'point', closest_parameters(ANCHOR, q)))

    def test_nine_axis_witness(self):
        path = Path(__file__).resolve().parent.parent / 'packing-witness' / 'nine-refined.json'
        data = json.loads(path.read_text())
        threshold = Threshold(Q(*data['clearance']))
        self.assertEqual(threshold.distance, Q(759276791, 10**9))
        for q, r in combinations(data['quaternions'], 2):
            self.assertTrue(clears(q, r, threshold))
            for method in ('chord', 'cross'):
                self.assertFalse(interval.excludes(point(q), point(r), threshold, method))
                self.assertFalse(interval.excludes_relative(point(q), point(r), threshold, method))
            self.assertFalse(interval.excludes_relative(point(q), point(r), threshold, 'clearance'))

    def test_reduced_formulas_and_relative_rotation(self):
        quaternions = tuple(tuple(map(Q, q)) for q in ((1, 0, 0, 0), (2, 3, -5, 1), (4, -2, 7, 5)))
        for first, second in combinations(quaternions, 2):
            relative = relative_quaternion(first, second)
            for method, arguments in (('chord', ()), ('cross', ()), ('point', (Q(3, 7), Q(-1, 4)))):
                a, b = polynomial_terms(numerators(first), numerators(second), method, arguments)
                c, d = reduced_terms(first, second, method, arguments)
                self.assertEqual(a*d, b*c)
                e, f = reduced_terms(ANCHOR, relative, method, arguments)
                self.assertEqual(a*f, b*e)
            a, b, c, d = (x**2 for x in relative)
            self.assertEqual(reduced_terms(ANCHOR, relative, 'chord'), (4*(b+d), a+b+c+d))
            self.assertEqual(reduced_terms(ANCHOR, relative, 'cross'), (16*b*d, 4*(b+c)*(a+d)))

    def test_regular_octagon(self):
        threshold = Threshold(None)
        # Squared chords for index differences 1 through 4 are
        # 2 - sqrt(2), 2, 2 + sqrt(2), and 4. Directions are all e_z.
        low, high = Q(414213562373, 10**12), Q(414213562374, 10**12)
        self.assertLess((1+low)**2, 2)
        self.assertGreater((1+high)**2, 2)
        zero = (Q(0), Q(0))
        positive, negative = (low, high), (-high, -low)
        scalar = lambda x: (Q(x), Q(x))
        boxes = (None, Box(0, (zero, zero, positive)), Box(0, (zero, zero, scalar(1))),
                 Box(3, (positive, zero, zero)), Box(3, (zero, zero, zero)),
                 Box(3, (negative, zero, zero)), Box(3, (scalar(-1), zero, zero)),
                 Box(0, (zero, zero, negative)))
        for left, right in combinations(boxes, 2):
            for method in ('chord', 'cross'):
                self.assertFalse(interval.excludes(left, right, threshold, method))
                self.assertFalse(interval.excludes_relative(left, right, threshold, method))
            self.assertFalse(interval.excludes_ball(left, right, threshold, 'chord'))
            self.assertFalse(interval.excludes_ball(left, right, threshold, 'point', (Q(1), Q(2))))
            self.assertFalse(interval.excludes_relative(left, right, threshold, 'clearance'))

    def test_signed_algebraic_coefficients(self):
        target = Threshold(None)
        for numerator, denominator, negative in ((0, 1, True), (1, 1, False),
                                                  (-1, -1, True), (0, -1, False),
                                                  (0, 0, False), (-1, 0, True)):
            self.assertEqual(target.negative_coefficient(numerator, denominator), negative)
        self.assertTrue(target.violates(Q(153, 200)**2, 1))

    def test_exact_enclosures_of_same_small_box(self):
        box = Box(0, ((Q(-1, 8), Q(1, 8)), (Q(0), Q(0)), (Q(0), Q(0))))
        threshold = Threshold(Q(1))
        self.assertTrue(interval.excludes_diameter(box, threshold))
        self.assertTrue(interval.excludes_ball(box, box, threshold, 'chord'))
        self.assertTrue(interval.excludes_cartesian(box, box, threshold, 'chord'))
        self.assertTrue(bernstein.excludes(None, box, threshold, 'chord'))
        lo, hi = box.children(0)
        self.assertEqual(lo.intervals[0][1], hi.intervals[0][0])
        for child in (lo, hi):
            self.assertTrue(bernstein.excludes(None, child, threshold, 'chord'))


if __name__ == '__main__':
    unittest.main()
