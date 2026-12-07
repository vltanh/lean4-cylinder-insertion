"""Check reflected lower bounds and Hall cut hypotheses."""

from fractions import Fraction as Q
import unittest
from unittest.mock import patch

from checker import replay_product
from inverse_four import suggest_inverse_four
from matching import separated_after_reflection, suggest_hall
from model import Box, Threshold


class MatchingTests(unittest.TestCase):
    def test_parallel_reflected_distance(self):
        axis = Box(0, ((Q(0), Q(0)),)*3)
        opposite = Box(3, ((Q(0), Q(0)),)*3)
        self.assertTrue(separated_after_reflection(None, axis))
        self.assertFalse(separated_after_reflection(None, opposite))

    def test_hall_rule_checks_threshold_and_full_family(self):
        radius = Q(1, 10**6)
        boxes = tuple(Box(0, ((-radius, radius), (Q(i, 10)-radius, Q(i, 10)+radius), (-radius, radius)))
                      for i in range(1, 9))
        with patch('matching.verify_ten_bound') as dependency:
            proof = suggest_hall(boxes, Threshold(Q(3, 4)))
            replay_product(boxes, Threshold(Q(3, 4)), proof)
            dependency.assert_called()
            with self.assertRaises(ValueError):
                replay_product(boxes[:-1], Threshold(None), proof)
            with self.assertRaises(ValueError):
                replay_product(boxes, Threshold(Q(749, 1000)), proof)
            with self.assertRaises(ValueError):
                replay_product(boxes, Threshold(None), {'hall': [1, 1]})

    def test_inverse_four_checks_direction_and_clearance(self):
        zero = Q(0), Q(0)
        boxes = tuple(Box(0, (zero, (Q(i, 5), Q(i + 1, 5)), zero)) for i in (0, 1, 2, 3))
        threshold = Threshold(Q(153, 200))
        with patch('inverse_four.verify_four_bound') as dependency:
            members, proof = suggest_inverse_four(boxes, threshold, distinct=True)
            self.assertEqual(members, (0, 1, 2))
            selected = tuple(boxes[i] for i in members)
            replay_product(selected, threshold, proof, distinct=True)
            dependency.assert_called()
            with self.assertRaises(ValueError):
                replay_product(selected, threshold, proof)
            with self.assertRaises(ValueError):
                replay_product(selected, Threshold(Q(749, 1000)), proof, distinct=True)
            with self.assertRaises(ValueError):
                replay_product(selected, threshold, {'inverse_four': [-1, 0, 1, 1]}, distinct=True)
            point_boxes = tuple(Box(0, (zero, (Q(i, 5), Q(i, 5)), zero)) for i in (1, 2, 3))
            replay_product(point_boxes, Threshold(None), proof)


if __name__ == '__main__':
    unittest.main()
