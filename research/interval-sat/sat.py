"""Regenerate the clique CNF from exact geometry and replay ASCII LRUP certificates."""

import argparse
import json
from pathlib import Path

from checker import bits, load, read_geometry, require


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


def encode_clique(graph, need):
    """Use an auxiliary occupancy bit per ancestor invoked by a certified conflict."""
    last, clauses = encode_at_least(len(graph.leaves), need)
    occupied = {key: i+1 for i, key in enumerate(graph.leaves)}
    for key in sorted(graph.excluded.keys() | graph.forbidden.keys()):
        if key not in occupied:
            last += 1
            occupied[key] = last
            for vertex in bits(graph.descendants(key)):
                clauses.append((-(vertex+1), last))
    selections_limited = set()
    for a in sorted(graph.excluded):
        for b in sorted(graph.excluded[a]):
            if a >= b:
                continue
            if not b.startswith(a):
                clauses.append((-occupied[a], -occupied[b]))
                continue
            # A leaf under b also occupies a. A nested exclusion constrains
            # distinct choices, so require at most one choice under b and
            # forbid every choice under a outside b when b is occupied.
            inside = graph.descendants(b)
            for vertex in bits(graph.descendants(a) & ~inside):
                clauses.append((-(vertex+1), -occupied[b]))
            if b not in selections_limited:
                prefix = None
                for vertex in bits(inside):
                    x = vertex+1
                    if prefix is None:
                        prefix = x
                    else:
                        last += 1
                        clauses.extend(((-prefix, -x), (-prefix, last), (-x, last)))
                        prefix = last
                selections_limited.add(b)
    for members in graph.products():
        clauses.append(tuple(-occupied[key] for key in members))
    return last, clauses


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
    args = parser.parse_args()
    threshold, axes, graph = read_geometry(load(args.geometry))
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
        label = 'the octagonal clearance' if threshold.distance is None else str(threshold.distance)
        print(f'Excluded {axes} tangent axes at clearance {label}.')


if __name__ == '__main__':
    main()
