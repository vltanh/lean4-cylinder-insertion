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

    def test_nested_conflict_keeps_single_selections(self):
        graph = ConflictGraph(('000', '001', '01', '1'), [('0', '00')])
        total, clauses = encode_clique(graph, 1)
        for inputs in product((False, True), repeat=4):
            expected = any(inputs) and all(not (inputs[i] and inputs[j])
                                           for i, j in ((0, 1), (0, 2), (1, 2)))
            extensions = (inputs + auxiliary for auxiliary in product((False, True), repeat=total-4))
            actual = any(all(any(values[abs(lit)-1] == (lit > 0) for lit in clause) for clause in clauses)
                         for values in extensions)
            self.assertEqual(actual, expected)

    def test_maximum_pivot_conflict_requires_its_designated_axis(self):
        vertices = ('00', '01', '1')
        graph = ConflictGraph(vertices, required=0b111, maximum=True,
                              pivot_conflicts=(('0', ('1',)), ('1', ('01',))))
        total, clauses = encode_clique(graph, 2)
        for inputs in product((False, True), repeat=len(vertices)):
            eligible = (inputs[0] and not inputs[2], inputs[1] and not inputs[2], inputs[2] and not inputs[1])
            expected = sum(inputs) >= 2 and any(eligible)
            extensions = (inputs + auxiliary for auxiliary in product((False, True), repeat=total-len(vertices)))
            actual = any(all(any(values[abs(lit)-1] == (lit > 0) for lit in clause) for clause in clauses)
                         for values in extensions)
            self.assertEqual(actual, expected)

    def test_lrup_requires_successful_units_and_conflict(self):
        clauses = [(1, 2), (-1,), (-2,)]
        check_lrup(2, clauses, StringIO('4 0 2 3 1 0\n'))
        for proof in ('4 0 1 2 3 0\n', '4 0 2 3 0\n', '4 0 2 -3 1 0\n', '4 d 2 0\n4 0 2 3 1 0\n'):
            with self.assertRaises(ValueError):
                check_lrup(2, clauses, StringIO(proof))


if __name__ == '__main__':
    unittest.main()
