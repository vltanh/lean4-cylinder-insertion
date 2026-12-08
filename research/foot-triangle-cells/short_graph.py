"""Necessary constraints on a subgraph of the actual short-foot graph."""
from itertools import combinations
from split_graph import sb


def graph_cuts(shape, cutoff):
    from fractions import Fraction
    if cutoff != Fraction(51, 200):
        raise ValueError('Graph constraints use the certified cutoff 51/200')
    # A parallel pair at angular width <=75 degrees certainly meets this cutoff.
    threshold = 75
    if sb(90-threshold)[0] <= cutoff:
        raise ValueError('The internal-pair angle does not guarantee the requested cutoff')
    flags = {}
    vertex_count = 0
    for typ in shape.split('-')[0]:
        if typ != '3':
            p = vertex_count
            gap = f'(- a{p} a{p+1})'
            flags[p, p+1] = (f'(or (and (<= {gap} {threshold})(>= {gap} (- {threshold}))) '
                             f'(>= {gap} {360-threshold})(<= {gap} (- {360-threshold})))')
            vertex_count += 1
        vertex_count += 1

    vertices = range(vertex_count)
    for p, q in combinations(vertices, 2):
        flags.setdefault((p, q), f'(not footlong{p}x{q})')
    clauses = []
    for p, q in combinations(vertices, 2):
        name = f'footshort{p}x{q}'
        clauses.append(f'(define-fun {name} () Bool {flags[p,q]})')
        flags[p, q] = name

    def edge(i, j):
        return flags[tuple(sorted((i, j)))]

    def at_most(bound, literals):
        return f'(assert ((_ at-most {bound}) ' + ' '.join(literals) + '))'

    for i in vertices:
        clauses.append(at_most(4, [edge(i, j) for j in vertices if i != j]))
    for i, j in combinations(vertices, 2):
        common = [f'(and {edge(i,k)} {edge(j,k)})' for k in vertices if k not in (i,j)]
        clauses.append(at_most(2, common))
    clauses.append(at_most(13, list(flags.values())))
    return '\n'.join(clauses)
