"""Check reflected lower bounds and Hall cut hypotheses."""

from fractions import Fraction as Q
import unittest
from unittest.mock import patch

from checker import replay_product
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


if __name__ == '__main__':
    unittest.main()
