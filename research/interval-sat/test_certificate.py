"""Replay a geometric proof and exercise failure paths in the certificate checker."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations
import unittest

from checker import ConflictGraph, replay, replay_clique, replay_pair
from discover import Search, clique_search
from model import Box, Threshold


class CertificateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        search = Search([2, 1], 3, 0, False)
        candidate, proof = search.run(1000, 1000, 0)
        if candidate is not None:
            raise AssertionError('Toy problem did not close')
        cls.document = search.document(proof)

    def test_toy(self):
        threshold, axes = replay(self.document)
        self.assertEqual((threshold.distance, axes), (2, 3))

    def test_missing_root_or_closed_half(self):
        for key in ('3', '01'):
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
