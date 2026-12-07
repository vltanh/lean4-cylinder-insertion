"""Check the strict transport cutoff and the full-nine hypothesis."""

from fractions import Fraction as Q
import unittest

from checker import replay_product
from model import Box, Threshold
from transport import TRANSPORT_BOUND


class TransportTests(unittest.TestCase):
    def test_rational_cutoff(self):
        x = Q(22, 63)
        self.assertLess(2 * (x - x**3/6 + x**5/120), Q(137, 200))
        self.assertEqual(TRANSPORT_BOUND, Q(153, 200))

    def test_transport_arity_and_threshold(self):
        box = Box(0, ((Q(-1, 64), Q(1, 64)),) * 3)
        boxes = (box,) * 8
        proof = {'transport': [[0, 1], [0, 1], [1, 1]]}
        replay_product(boxes, Threshold(TRANSPORT_BOUND), proof)
        replay_product(boxes, Threshold(None), proof)
        with self.assertRaises(ValueError):
            replay_product(boxes[:-1], Threshold(None), proof)
        with self.assertRaises(ValueError):
            replay_product(boxes, Threshold(Q(3, 4)), proof)


if __name__ == '__main__':
    unittest.main()
