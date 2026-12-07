"""Regenerate the clique CNF from exact geometry and replay ASCII LRUP certificates."""

import argparse
import json
from pathlib import Path

from checker import bits, exclusion_summary, load, read_geometry, require, require_octagon_theorem


def neg(literal):
    return not literal if type(literal) is bool else -literal


def encode_at_least(variables, need):
    """Sequential counter s[i,j] iff at least j of x[1], ..., x[i] hold."""
    if need > variables:
        return variables, [()]
    clauses = []
    previous = [True] + [False] * need
    last = variables

    def append(*clause):
        if not any(literal is True for literal in clause):
            clauses.append(tuple(literal for literal in clause if literal is not False))

    for x in range(1, variables+1):
        current = [True] + [False] * need
        for j in range(1, min(x, need)+1):
            last += 1
            y, a, b = last, previous[j], previous[j-1]
            current[j] = y
            # y iff a or (x and b).
            append(-y, a, x)
            append(-y, a, b)
            append(neg(a), y)
            append(-x, neg(b), y)
        previous = current
    append(previous[need])
    return last, clauses


class CliqueCNF:
    """Use an auxiliary occupancy bit per ancestor invoked by a certified conflict."""

    def __init__(self, graph, need):
        self.graph = graph
        self.last, self.clauses = encode_at_least(len(graph.leaves), need)
        self.pivot_choices = {}
        self.pivot_occupied = {}
        if graph.maximum:
            for vertex in bits(graph.required):
                self.last += 1
                self.pivot_choices[vertex] = self.last
                self.pivot_occupied[graph.leaves[vertex]] = self.last
                self.clauses.append((-self.last, vertex+1))
            self.clauses.append(tuple(self.pivot_choices.values()))
        elif graph.required is not None:
            self.clauses.append(tuple(vertex+1 for vertex in bits(graph.required)))
        self.occupied = {key: i+1 for i, key in enumerate(graph.leaves)}
        self.limited = set()
        for key in sorted(graph.excluded.keys() | graph.forbidden.keys()):
            self.occupancy(key)
        for a in sorted(graph.excluded):
            for b in sorted(graph.excluded[a]):
                if a < b:
                    self.pair(a, b)
        for members in graph.products():
            self.forbid(members)
        for pivot, others in graph.pivot_products():
            self.forbid_pivot(pivot, others)

    def occupancy(self, key):
        if key not in self.occupied:
            self.last += 1
            self.occupied[key] = self.last
            for vertex in bits(self.graph.descendants(key)):
                self.clauses.append((-(vertex+1), self.last))
        return self.occupied[key]

    def pair(self, a, b):
        if not b.startswith(a):
            self.clauses.append((-self.occupancy(a), -self.occupancy(b)))
            return
        # A leaf under b also occupies a. A nested exclusion constrains
        # distinct choices, so require at most one choice under b and
        # forbid every choice under a outside b when b is occupied.
        inside = self.graph.descendants(b)
        occupied = self.occupancy(b)
        for vertex in bits(self.graph.descendants(a) & ~inside):
            self.clauses.append((-(vertex+1), -occupied))
        if b not in self.limited:
            prefix = None
            for vertex in bits(inside):
                x = vertex+1
                if prefix is None:
                    prefix = x
                else:
                    self.last += 1
                    self.clauses.extend(((-prefix, -x), (-prefix, self.last), (-x, self.last)))
                    prefix = self.last
            self.limited.add(b)

    def forbid(self, members):
        self.clauses.append(tuple(-self.occupancy(key) for key in members))

    def forbid_pivot(self, pivot, others):
        candidates = self.graph.descendants(pivot) & self.graph.required
        if not candidates:
            return
        if pivot not in self.pivot_occupied:
            self.last += 1
            self.pivot_occupied[pivot] = self.last
            for vertex in bits(candidates):
                self.clauses.append((-self.pivot_choices[vertex], self.last))
        self.clauses.append((-self.pivot_occupied[pivot], *(-self.occupancy(key) for key in others)))


def encode_clique(graph, need):
    encoding = CliqueCNF(graph, need)
    return encoding.last, encoding.clauses


class IncrementalClique:
    """Use an incremental SAT solver to find candidate leaves at a fixed mesh."""

    def __init__(self, graph, need):
        from pysat.solvers import Cadical195

        self.need = need
        self.encoding = CliqueCNF(graph, need)
        self.solver = Cadical195(bootstrap_with=self.encoding.clauses)
        self.encoding.clauses.clear()

    def flush(self):
        self.solver.append_formula(self.encoding.clauses)
        self.encoding.clauses.clear()

    def close(self):
        self.solver.delete()

    def candidate(self):
        self.flush()
        if not self.solver.solve():
            return None
        leaves = self.encoding.graph.leaves
        model = self.solver.get_model()
        vertices = [literal-1 for literal in model if 0 < literal <= len(leaves)]
        require(len(vertices) >= self.need, 'Incomplete SAT cardinality model')
        if self.encoding.graph.required is not None:
            if self.encoding.graph.maximum:
                positive = set(literal for literal in model if literal > len(leaves))
                chosen = next((vertex for vertex in vertices if self.encoding.pivot_choices.get(vertex) in positive), None)
            else:
                chosen = next((vertex for vertex in vertices if self.encoding.graph.required & (1 << vertex)), None)
            require(chosen is not None, 'SAT model is missing its required direction pivot')
            vertices.remove(chosen)
            vertices.insert(0, chosen)
        return [leaves[vertex] for vertex in vertices[:self.need]]


def write_dimacs(stream, variables, clauses):
    stream.write(f'p cnf {variables} {len(clauses)}\n')
    for clause in clauses:
        stream.write(' '.join(map(str, (*clause, 0))) + '\n')


def check_lrup(variables, clauses, stream):
    """Accept LRAT additions with positive RUP hints and an empty conclusion."""
    active = dict(enumerate(map(frozenset, clauses), 1))
    last = len(clauses)
    empty_derived = False
    for line_number, line in enumerate(stream, 1):
        pieces = line.split()
        if not pieces or pieces[0] == 'c':
            continue
        ident = int(pieces[0])
        if len(pieces) > 1 and pieces[1] == 'd':
            ids = tuple(map(int, pieces[2:]))
            require(ids and ids[-1] == 0 and all(clause in active for clause in ids[:-1]),
                    f'Invalid LRUP deletion on line {line_number}')
            for clause in ids[:-1]:
                active.pop(clause, None)
            continue
        require(ident > last, f'Non-increasing LRUP identifier on line {line_number}')
        last = ident
        values = tuple(map(int, pieces[1:]))
        end = values.index(0)
        clause, hints = frozenset(values[:end]), values[end+1:-1]
        require(len(values) > end+1 and values[-1] == 0 and all(0 < abs(x) <= variables for x in clause),
                f'Malformed LRUP addition on line {line_number}')
        assignment = {-x for x in clause}
        conflict = any(-x in assignment for x in assignment)
        for hint in hints:
            require(not conflict and hint in active, f'Invalid LRUP hint on line {line_number}')
            source = active[hint]
            require(not source & assignment, f'Already satisfied LRUP hint on line {line_number}')
            unresolved = {x for x in source if -x not in assignment}
            require(len(unresolved) <= 1, f'Non-unit LRUP hint on line {line_number}')
            if unresolved:
                assignment.update(unresolved)
            else:
                conflict = True
        require(conflict, f'LRUP addition did not propagate a conflict on line {line_number}')
        active[ident] = clause
        empty_derived |= not clause
    require(empty_derived, 'LRUP proof has no empty conclusion')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('geometry', type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--dimacs', type=Path)
    mode.add_argument('--check-lrup', type=Path)
    parser.add_argument('--variables', type=Path, help='write the leaf-to-variable mapping with --dimacs')
    parser.add_argument('--octagon-insertion', action='store_true', help='require geometry for the nine-axis theorem')
    args = parser.parse_args()
    document = load(args.geometry)
    threshold, axes, graph = read_geometry(document)
    if args.octagon_insertion:
        require_octagon_theorem(threshold, axes)
    variables, clauses = encode_clique(graph, axes - 1)
    if args.dimacs:
        with args.dimacs.open('x') as stream:
            write_dimacs(stream, variables, clauses)
        if args.variables:
            with args.variables.open('x') as stream:
                json.dump({key: index + 1 for key, index in graph.indices.items()}, stream, sort_keys=True)
    else:
        if args.variables:
            parser.error('--variables requires --dimacs')
        with args.check_lrup.open() as stream:
            check_lrup(variables, clauses, stream)
        print(exclusion_summary(document, threshold, axes, args.octagon_insertion))


if __name__ == '__main__':
    main()
