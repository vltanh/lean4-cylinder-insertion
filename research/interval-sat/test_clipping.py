"""Check that anchor clipping preserves feasible axes and has conditional scope."""

from fractions import Fraction as Q
import unittest

from checker import replay_pair, replay_product
from discover import joint_clip_test, product_test
from interval import clip_product, clip_to_anchor, excludes_relative
from model import Box, Threshold


class AnchorClippingTests(unittest.TestCase):
    def test_parallel_contact_retained(self):
        zero = (Q(0), Q(0))
        box = Box(0, (zero, zero, (Q(0), Q(1))))
        clipped = clip_to_anchor(box, Threshold(None), 4)
        lo, hi = clipped.intervals[2]
        self.assertEqual((lo, hi), (Q(3, 8), Q(1)))
        # The exact contact lies at sqrt(2)-1.
        self.assertLess((1+lo)**2, 2)
        self.assertGreater((1+hi)**2, 2)

    def test_replay_requires_the_anchor_for_a_clipped_conflict(self):
        zero = (Q(0), Q(0))
        box = Box(0, (zero, zero, (Q(0), Q(1, 2))))
        threshold = Threshold(None)
        self.assertFalse(excludes_relative(box, box, threshold, 'chord'))
        proof = {'anchor_clip': 4, 'proof': {'test': 'chord', 'bound': 'relative'}}
        replay_pair(box, box, threshold, proof, anchored=True)
        with self.assertRaises(ValueError):
            replay_pair(box, box, threshold, proof)

    def test_joint_clipping_proves_inconsistent_pair_choices(self):
        zero = (Q(0), Q(0))
        boxes = tuple(Box(0, (zero, zero, bounds))
                      for bounds in ((Q(-1), Q(-3, 4)), (Q(-1), Q(5, 8)), (Q(1, 8), Q(5, 8))))
        threshold = Threshold(Q(1))
        self.assertIsNone(product_test(boxes, threshold, 0))
        self.assertIsNone(product_test(tuple(clip_to_anchor(box, threshold, 3) for box in boxes), threshold, 0))
        proof = joint_clip_test(boxes, threshold, 3, False)
        replay_product(boxes, threshold, proof)
        with self.assertRaises(ValueError):
            replay_product(boxes, threshold, proof['proof'])
        with self.assertRaises(ValueError):
            replay_product(boxes, threshold, dict(proof, joint_clip=True))
    def test_joint_clipping_keeps_a_feasible_parallel_axis(self):
        zero = (Q(0), Q(0))
        point = Box(0, (zero, zero, (Q(1), Q(1))))
        arc = Box(0, (zero, zero, (Q(0), Q(1))))
        # At clearance 3/4 the midpoint in angle clears the anchor and the point box.
        lo, hi = clip_product((point, arc), Threshold(Q(3, 4)), 4)[1].intervals[2]
        self.assertLessEqual((1+lo)**2, 2)
        self.assertGreaterEqual((1+hi)**2, 2)


if __name__ == '__main__':
    unittest.main()
