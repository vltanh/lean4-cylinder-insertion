"""Check cardinality semantics and reject invalid clausal proof steps."""

from io import StringIO
from itertools import product
from pathlib import Path
import unittest

from checker import ConflictGraph
from sat import check_lrup, encode_at_least, encode_clique


class SATTests(unittest.TestCase):
    def test_cardinality_encoding(self):
        for variables in range(4):
            for need in range(variables+2):
                total, clauses = encode_at_least(variables, need)
                for inputs in product((False, True), repeat=variables):
                    extends = False
                    for auxiliary in product((False, True), repeat=total-variables):
                        values = inputs + auxiliary
                        extends |= all(any(values[abs(lit)-1] == (lit > 0) for lit in clause)
                                       for clause in clauses)
                    self.assertEqual(extends, sum(inputs) >= need)

    def test_triangle_exclusion_on_five_cycle(self):
        vertices = ('000', '001', '010', '011', '100')
        graph = ConflictGraph(vertices, [(u, v) for i, u in enumerate(vertices)
                                          for j, v in enumerate(vertices) if j-i in (2, 3)])
        proof = Path(__file__).with_name('fixtures') / 'cycle.lrat'
        with proof.open() as stream:
            check_lrup(*encode_clique(graph, 3), stream)

    def test_lrup_requires_successful_units_and_conflict(self):
        clauses = [(1, 2), (-1,), (-2,)]
        check_lrup(2, clauses, StringIO('4 0 2 3 1 0\n'))
        for proof in ('4 0 1 2 3 0\n', '4 0 2 3 0\n', '4 0 2 -3 1 0\n', '4 d 2 0\n4 0 2 3 1 0\n'):
            with self.assertRaises(ValueError):
                check_lrup(2, clauses, StringIO(proof))


if __name__ == '__main__':
    unittest.main()
