"""Check anchor-pair coverage in geometry, clique replay, and SAT."""

from fractions import Fraction as Q
from itertools import combinations
import unittest
from unittest.mock import patch

from checker import ConflictGraph, box_reflections, canonical_pivot_flag, pivot_cutoff, replay_clique, replay_pivot_conflict
from discover import clique_search
from model import Box, Threshold, clears, frame
from pivot import CUTOFF, EULER_CUTOFF, may_be_canonical_pivot, may_be_close_to_anchor, validate_pivot_threshold
from sat import encode_clique
from shards import remaining_after, shard_vertices


class PivotTests(unittest.TestCase):
    def test_direction_box_bound(self):
        fixed = lambda x: (Q(x), Q(x))
        near = Box(0, (fixed(0), fixed(0), fixed(1)))
        reversed_axis = Box(1, (fixed(0), fixed(0), fixed(0)))
        transverse = Box(0, (fixed(1), fixed(0), fixed(0)))
        spanning = Box(0, ((Q(0), Q(1)), fixed(0), fixed(0)))
        self.assertTrue(may_be_close_to_anchor(near))
        self.assertTrue(may_be_close_to_anchor(reversed_axis))
        self.assertTrue(may_be_close_to_anchor(spanning))
        self.assertFalse(may_be_close_to_anchor(transverse))

    def test_threshold_validation(self):
        with patch('pivot.replay_direction_bound') as replay:
            validate_pivot_threshold(Threshold(Q(153, 200)), 9)
            validate_pivot_threshold(Threshold(None), 9)
            replay.assert_called()
            with self.assertRaises(ValueError):
                validate_pivot_threshold(Threshold(Q(3, 4)), 9)
            with self.assertRaises(ValueError):
                validate_pivot_threshold(Threshold(None), 8)

    def test_checkpoint_cutoff_preserves_its_pivot_mask(self):
        fixed = lambda x: (Q(x), Q(x))
        box = Box(0, (fixed(Q(2, 5)), fixed(0), fixed(0)))
        self.assertEqual(pivot_cutoff({'near_direction': True}), EULER_CUTOFF)
        self.assertEqual(pivot_cutoff({'near_direction': [39, 50]}), Q(39, 50))
        self.assertTrue(may_be_close_to_anchor(box, EULER_CUTOFF))
        self.assertFalse(may_be_close_to_anchor(box, CUTOFF))

    def test_canonical_pivot_covers_both_dominant_coordinates(self):
        small, middle = Q(1, 10), Q(1, 2)
        fixed = lambda value: (value, value)
        scalar_dominant = Box(0, tuple(map(fixed, (small, small, middle))))
        last_dominant = Box(3, tuple(map(fixed, (middle, small, small))))
        reversed_pivot = Box(1, tuple(map(fixed, (small, -middle, -small))))
        for reverse_fourth in (False, True):
            self.assertTrue(may_be_canonical_pivot(scalar_dominant, CUTOFF, reverse_fourth))
            self.assertEqual(may_be_canonical_pivot(last_dominant, CUTOFF, reverse_fourth), not reverse_fourth)
            self.assertEqual(may_be_canonical_pivot(reversed_pivot, CUTOFF, reverse_fourth), reverse_fourth)
        boundary = Box(0, ((-small, Q(0)), fixed(small), fixed(middle)))
        wrong_sign = Box(0, (fixed(-small), fixed(small), fixed(middle)))
        self.assertTrue(may_be_canonical_pivot(boundary, CUTOFF, True))
        self.assertFalse(may_be_canonical_pivot(wrong_sign, CUTOFF, True))
        off_axis = Box(0, (fixed(Q(1)), fixed(Q(0)), fixed(Q(0))))
        self.assertFalse(may_be_canonical_pivot(off_axis, CUTOFF, False))

    def test_canonical_pivot_requires_the_certified_cutoff(self):
        self.assertTrue(canonical_pivot_flag({'canonical_pivot': True}, CUTOFF))
        for value, cutoff in ((True, None), (True, Q(1, 3)), (1, CUTOFF)):
            with self.assertRaisesRegex(ValueError, 'certified close direction pair'):
                canonical_pivot_flag({'canonical_pivot': value}, cutoff)

    def test_reflected_boxes_use_the_fixed_chart_coordinate(self):
        for chart in range(4):
            box = Box(chart, tuple((Q(i, 4), Q(i, 4)) for i in (1, 2, 3)))
            p, u = frame(box.center())
            for x, z in ((-1, 1), (1, -1), (-1, -1)):
                image = box.reflected(x, z)
                self.assertEqual(image.reflected(x, z), box)
                self.assertEqual(frame(image.center()), ((x*p[0], p[1], z*p[2]), (x*z*u[0], z*u[1], u[2])))

    def test_reflected_conflicts_and_products_are_encoded(self):
        boxes = {f'0{i}{j}': child for i, branch in enumerate(Box.root(0).children(0))
                 for j, child in enumerate(branch.children(2))}
        leaves = tuple(boxes)
        graph = ConflictGraph(leaves, reflections=box_reflections(boxes))
        self.assertEqual(set(graph.add('000', '001')), {('000', '001'), ('010', '011')})
        self.assertEqual(graph.add('010', '011'), [])
        self.assertEqual(set(graph.forbid(leaves[:3])), set(combinations(leaves, 3)))
        _, clauses = encode_clique(graph, 3)
        self.assertIn((-3, -4), clauses)
        self.assertIn((-2, -3, -4), clauses)

        del boxes['011']
        graph = ConflictGraph(tuple(boxes), reflections=box_reflections(boxes))
        self.assertEqual(graph.add('000', '001'), [('000', '001')])

    def test_clique_with_a_required_vertex(self):
        vertices = ('0', '1', '2', '3')
        graph = ConflictGraph(vertices, [('0', '1'), ('0', '2')], required=1)
        self.assertEqual(set(clique_search(graph, 2)[0]), {'0', '3'})
        candidate, proof = clique_search(graph, 3)
        self.assertIsNone(candidate)
        replay_clique(graph, 3, proof)
        with self.assertRaises(ValueError):
            replay_clique(graph, 3, {'no_pivot': True})
        _, clauses = encode_clique(graph, 3)
        self.assertIn((1,), clauses)

    def test_clique_replay_matches_pivot_search(self):
        labels = ('0', '1', '2', '3')
        pairs = list(combinations(labels, 2))
        for word in range(1 << len(pairs)):
            conflicts = {pair for bit, pair in enumerate(pairs) if word & (1 << bit)}
            graph = ConflictGraph(labels, conflicts, required=0b0101)
            candidate, proof = clique_search(graph, 3)
            exists = any(('0' in triple or '2' in triple) and
                         not any(pair in conflicts for pair in combinations(triple, 2))
                         for triple in combinations(labels, 3))
            self.assertEqual(candidate is not None, exists)
            if candidate is None:
                replay_clique(graph, 3, proof)

    def test_pivot_shards_keep_earlier_nonpivot_vertices(self):
        graph = ConflictGraph(('0', '1', '2', '3'), required=0b1010)
        self.assertEqual(shard_vertices(graph), (1, 3))
        self.assertEqual(remaining_after(graph, 1), 0b1101)
        self.assertEqual(remaining_after(graph, 3), 0b0101)

    def test_maximum_pivot_cut_preserves_the_underlying_axes(self):
        fixed = lambda *values: Box(0, tuple((value, value) for value in values))
        pivot = fixed(Q(3, 10), Q(0), Q(1, 2))
        other = fixed(Q(0), Q(0), Q(-1, 2))
        quaternions = ((1, 0, 0, 0), pivot.center(), other.center())
        self.assertTrue(all(clears(a, b, Threshold(None)) for a, b in combinations(quaternions, 2)))
        replay_pivot_conflict((pivot, other), {'closer_pair': [-1, 1]}, False)
        with self.assertRaisesRegex(ValueError, 'not certified'):
            replay_pivot_conflict((pivot, pivot), {'closer_pair': [-1, 1]}, False)

    def test_maximum_pivot_shards_fix_the_role_without_removing_earlier_axes(self):
        graph = ConflictGraph(('00', '01', '10'), required=0b011, maximum=True,
                              pivot_conflicts=(('00', ('01',)), ('00', ('10',))))
        self.assertEqual(remaining_after(graph, 1), 0b101)
        candidate, proof = clique_search(graph, 1, remaining_after(graph, 0), 0b001, fixed_pivot=0)
        self.assertIsNone(candidate)
        replay_clique(graph, 1, proof, remaining_after(graph, 0), 0b001, fixed_pivot=0)
        with self.assertRaises(ValueError):
            replay_clique(graph, 1, proof, remaining_after(graph, 0), 0b001)
        self.assertEqual(clique_search(graph, 2)[0][0], '01')


if __name__ == '__main__':
    unittest.main()
