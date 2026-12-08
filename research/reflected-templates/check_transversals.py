"""Independently recover the template census by hitting four-vertex independent sets."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
from audit_templates import EDGES, adjacency, maps_to

INDEX = {e: i for i, e in enumerate(EDGES)}
GROUPS = ((0, 1, 2), (3, 4), (5, 6), (7, 8))

def edge(i,j):
    return 1 << INDEX[tuple(sorted((i,j)))]

def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit

def covers(clauses):
    """Enumerate inclusion-minimal hitting sets without duplicate branches."""
    covered = {e: sum(1 << i for i,c in enumerate(clauses) if c & e)
               for c in clauses for e in bits(c)}
    def visit(chosen, excluded, pending):
        # Each chosen edge must still cover some four-set by itself.
        private = dict((e,covered[e]) for e in bits(chosen))
        for e in private:
            for f in private:
                if e != f:
                    private[e] &= ~covered[f]
            if not private[e]:
                return
        if not pending:
            yield chosen
            return
        clause = min((clauses[b.bit_length()-1] & ~excluded for b in bits(pending)),
                     key=int.bit_count)
        for e in bits(clause):
            yield from visit(chosen | e, excluded, pending & ~covered[e])
            excluded |= e
    return set(visit(0, 0, (1 << len(clauses))-1))

def representatives(sets):
    maps = []
    for triangle in permutations(GROUPS[0]):
        for pairs in permutations(GROUPS[1:]):
            for reversals in product((False,True),repeat=3):
                order = list(triangle)
                for pair, rev in zip(pairs,reversals):
                    order.extend(reversed(pair) if rev else pair)
                maps.append({edge(u,v):edge(order[u],order[v])for u,v in EDGES})
    while sets:
        first = min(sets)
        edges = tuple(bits(first))
        orbit = {sum(f[e] for e in edges) for f in maps}
        assert orbit <= sets
        sets -= orbit
        yield first

def contains(big, small):
    return next(maps_to(adjacency(small), adjacency(big)), None) is not None

def minimal(graphs):
    kept = []
    for graph in sorted(graphs, key=lambda w:(w.bit_count(),w)):
        if not any(contains(graph,k) for k in kept):
            kept.append(graph)
    return kept

def repair(graph):
    if graph.bit_count() < 11:
        return [edge(i,j) for i,j in EDGES if not graph & edge(i,j)]
    a = adjacency(graph)
    for i,j in EDGES:
        if a[i] >> j & 1:
            continue
        others = [k for k in range(9) if k not in (i,j) and not (a[i] | a[j]) >> k & 1]
        if len(others) >= 5:
            return [edge(i,j), *[edge(v,k) for k in others[:5] for v in (i,j)]]
    return []

def strengthen(initial):
    seen_by_degree = {}
    valid = []
    def visit(g):
        degrees = tuple(sorted(mask.bit_count() for mask in adjacency(g)))
        seen = seen_by_degree.setdefault(degrees, [])
        if any(contains(h,g) for h in seen):
            return
        seen.append(g)
        possible_edges = repair(g)
        if not possible_edges:
            valid.append(g)
        for e in possible_edges:
            visit(g | e)
    for g in initial:
        visit(g)
    return minimal(valid)

if __name__ == '__main__':
    factor = sum(edge(i,j) for group in GROUPS for i,j in combinations(group,2))
    clauses = [sum(edge(i,j) for i,j in combinations(selection,2)) for selection in product(*GROUPS)]
    labeled = covers(clauses)
    print('labeled minimal covers',len(labeled))
    fixed = list(representatives(labeled))
    print('orbits preserving factor',len(fixed))
    base = minimal([factor | s for s in fixed])
    print('spanning minimal before edge-count/common-neighbor checks', len(base))
    result = strengthen(base)
    expected = [int(line.split()[1]) for line in Path(__file__).with_name('templates.txt').read_text().splitlines()]
    def equivalent(a,b):
        return a.bit_count()==b.bit_count() and contains(a,b)
    for r in result:
        assert sum(equivalent(r,g) for g in expected)==1
    for g in expected:
        assert sum(equivalent(r,g) for r in result)==1
    print('verified templates',len(result),sorted(Counter(g.bit_count() for g in result).items()))
