"""Replay a geometric proof and exercise failure paths in the certificate checker."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import unittest

from checker import ConflictGraph, exclusion_summary, read_geometry, replay, replay_clique, replay_pair, replay_product
from discover import Search, clique_search, product_test
from model import Box, Threshold, chart_coordinates, relative_quaternion, reverse_direction
from shards import find_shard, geometry_digest, replay_shards


class CertificateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        search = Search([2, 1], 3, 0, False)
        candidate, proof = search.run(1000, 1000, 0, uniform=True)
        if candidate is not None:
            raise AssertionError('Toy problem did not close')
        cls.document = search.document(proof)

    def test_toy(self):
        threshold, axes = replay(self.document)
        self.assertEqual((threshold.distance, axes), (2, 3))

    def test_skew_only_proof_requires_distinct_directions(self):
        opposite = Box(3, ((Q(0), Q(0)),)*3)
        threshold = Threshold(Q(153, 200))
        proof = {'test': 'skew', 'bound': 'relative'}
        replay_pair(None, opposite, threshold, proof, distinct=True)
        with self.assertRaisesRegex(ValueError, 'requires distinct directions'):
            replay_pair(None, opposite, threshold, proof)
        with self.assertRaisesRegex(ValueError, 'strictly below'):
            read_geometry(dict(self.document, distinct_directions=True))
        with self.assertRaisesRegex(ValueError, 'strictly below'):
            read_geometry(dict(self.document, threshold='octagon', distinct_directions=True))

        search = Search([153, 200], 9, 0, False, True, distinct=True)
        checkpoint = dict(search.document(None), search_counters={})
        self.assertTrue(Search.resume(checkpoint, False).document(None)['distinct_directions'])
        unconditional = {key: value for key, value in checkpoint.items() if key != 'distinct_directions'}
        self.assertNotEqual(geometry_digest(checkpoint), geometry_digest(unconditional))
        self.assertIn('with pairwise distinct directions', exclusion_summary(checkpoint, threshold, 9))
        self.assertIn('at the octagonal clearance', exclusion_summary(checkpoint, threshold, 9, octagon=True))

    def test_cover_preserves_the_rational_nine_axis_packing(self):
        path = Path(__file__).resolve().parent.parent / 'packing-witness' / 'nine-refined.json'
        data = json.loads(path.read_text())
        search = Search(data['clearance'], 9, 0, False, True)
        _, proof = search.run(40, 500, 0, probe_budget=30, triple_depth=2)
        self.assertIsNone(proof)
        document = search.document(proof)
        _, _, graph, boxes = read_geometry(document, include_boxes=True)
        selected, allowed = 0, graph.all
        quaternions = data['quaternions']
        for q in quaternions[1:]:
            relative = relative_quaternion(quaternions[0], q)
            chart, coordinates = chart_coordinates(relative)
            if chart >= 2:
                mapped = reverse_direction(relative)
                chart -= 2
                coordinates = tuple(Q(x, mapped[chart]) for i, x in enumerate(mapped) if i != chart)
            leaf = next(key for key in graph.leaves if boxes[key].chart == chart and
                        all(lo <= x <= hi for x, (lo, hi) in zip(coordinates, boxes[key].intervals)))
            vertex = graph.indices[leaf]
            self.assertTrue(allowed & (1 << vertex))
            allowed = graph.include(vertex, allowed, selected)
            selected |= 1 << vertex

    def test_resume_and_reverse_cover(self):
        search = Search([2, 1], 3, 0, False, True)
        _, proof = search.run(25, 1000, 0)
        self.assertIsNone(proof)
        checkpoint = dict(search.document(proof), search_counters=dict(search.stats))
        resumed = Search.resume(checkpoint, False)
        _, proof = resumed.run(1000, 1000, 0)
        document = resumed.document(proof)
        replay(document)
        document['cover']['2'] = {'reverse': '1'}
        with self.assertRaises(ValueError):
            replay(document)

    def test_shards(self):
        _, _, graph = read_geometry(self.document)
        middle = len(graph.leaves) // 2
        _, first = find_shard(self.document, 0, middle)
        _, second = find_shard(self.document, middle, len(graph.leaves))
        replay_shards(self.document, [second, first])
        for shards in ([first], [first, first, second], [second]):
            with self.assertRaises(ValueError):
                replay_shards(self.document, shards)

    def test_missing_root_or_closed_half(self):
        child = next(key + '1' for key, record in self.document['cover'].items() if 'split' in record)
        for key in ('3', child):
            document = deepcopy(self.document)
            del document['cover'][key]
            with self.assertRaises(ValueError):
                replay(document)

    def test_invalid_pair_bound(self):
        document = deepcopy(self.document)
        document['conflicts'][0][2] = {'test': 'chord', 'bound': 'diameter'}
        with self.assertRaises(ValueError):
            replay(document)

    def test_product_split(self):
        limits = ((Q(-1, 16), Q(1, 16)),) + ((Q(0), Q(0)),)*2
        box = Box(0, limits)
        proof = {'test': 'chord', 'bound': 'relative'}
        split = {'split': [1, 0], 'children': [proof, proof]}
        replay_pair(None, box, Threshold(Q(1)), split)
        with self.assertRaises(ValueError):
            replay_pair(None, box, Threshold(Q(1)), {'split': [1, 0], 'children': [proof]})
        proof = product_test((box, box, box), Threshold(Q(1)), 1)
        replay_product((box, box, box), Threshold(Q(1)), proof)
        with self.assertRaises(ValueError):
            replay_product((box, box, box), Threshold(Q(1)), {'pair': [-2, 2], 'proof': split})

    def test_product_exclusion_propagates_to_descendants(self):
        vertices = ('0', '10', '11', '20', '21')
        graph = ConflictGraph(vertices, [(a, b) for a, b in combinations(vertices, 2) if a[0] == b[0]],
                              [('0', '1', '2')])
        self.assertIsNotNone(clique_search(graph, 2)[0])
        clique, proof = clique_search(graph, 3)
        self.assertIsNone(clique)
        replay_clique(graph, 3, proof)

    def test_wrong_threshold(self):
        document = deepcopy(self.document)
        document['threshold'] = 'octagon'
        with self.assertRaises(ValueError):
            replay(document)

    def test_odd_cycle_needs_branching(self):
        cycle = ['000', '001', '010', '011', '100']
        edges = {frozenset((a, b)) for a, b in zip(cycle, cycle[1:] + cycle[:1])}
        graph = ConflictGraph(cycle, ((a, b) for a, b in combinations(cycle, 2) if frozenset((a, b)) not in edges))
        self.assertIsNotNone(clique_search(graph, 2)[0])
        clique, proof = clique_search(graph, 3)
        self.assertIsNone(clique)
        self.assertIn('try', proof)
        replay_clique(graph, 3, proof)
        with self.assertRaises(ValueError):
            replay_clique(graph, 3, {'colors': [cycle]})

    def test_ancestor_exclusion(self):
        graph = ConflictGraph(('000', '001', '011', '10'), [('00', '1')])
        self.assertEqual(graph.incompatible(0), 8)
        self.assertEqual(graph.incompatible(3), 3)


if __name__ == '__main__':
    unittest.main()
