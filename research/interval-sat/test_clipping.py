"""Check that anchor clipping preserves feasible axes and has conditional scope."""

from fractions import Fraction as Q
import unittest

from checker import replay_pair
from interval import clip_to_anchor, excludes_relative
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


if __name__ == '__main__':
    unittest.main()
