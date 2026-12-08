"""Classify nine-vertex graphs with a fractional perfect matching and independence number at most three."""
from itertools import combinations
from time import perf_counter

N = 9
EDGES = list(combinations(range(N), 2))

def edge(i, j):
    return 1 << EDGES.index(tuple(sorted((i, j))))

def mask(pairs):
    return sum(edge(i, j) for i, j in pairs)

def perfect_matchings(vertices):
    if not vertices:
        yield 0
        return
    a, *others = vertices
    for j, b in enumerate(others):
        for m in perfect_matchings(others[:j] + others[j+1:]):
            yield m | edge(a, b)

FOURS = [mask(combinations(vertices, 2)) for vertices in combinations(range(N), 4)]
FACTORS = [mask(combinations(t, 2)) | m for t in combinations(range(N), 3)
           for m in perfect_matchings([i for i in range(N) if i not in t])]
UNIVERSE = (1 << len(EDGES)) - 1

def classify(k):
    inside = mask(combinations(range(k), 2))
    cycle = mask((i, (i + 1) % k) for i in range(k))
    pairs = mask((i, i + 1) for i in range(k, N, 2))
    solutions = []
    nodes = 0
    def extend(on, off):
        nonlocal nodes
        nodes += 1
        while True:
            pending = []
            force_on = force_off = 0
            for clauses, satisfied, forbidden, positive in (
                    (FOURS, on, off, True), (FACTORS, off, on, False)):
                for clause in clauses:
                    if clause & satisfied:
                        continue
                    unknown = clause & ~forbidden
                    if not unknown:
                        return
                    if unknown & (unknown - 1) == 0:
                        if positive:
                            force_on |= unknown
                        else:
                            force_off |= unknown
                    else:
                        pending.append(unknown)
            on |= force_on
            off |= force_off
            if on & off:
                return
            if not (force_on | force_off):
                break
        unknown = UNIVERSE & ~(on | off)
        if not unknown:
            solutions.append(on)
            return
        # Branch on one edge from a shortest currently unresolved clause.
        chosen = min(pending, key=int.bit_count) if pending else unknown
        bit = chosen & -chosen
        extend(on | bit, off)
        extend(on, off | bit)
    extend(cycle | pairs, inside ^ cycle)
    expected = [cycle | mask(combinations(range(k, N), 2))] if k == 5 else []
    assert solutions == expected
    return nodes, len(solutions)

if __name__ == '__main__':
    assert len(set(FOURS)) == 126 and len(set(FACTORS)) == 1260
    for k in (5, 7, 9):
        t=perf_counter()
        nodes, number = classify(k)
        print(f'C{k}: {number} exceptions, {nodes} search nodes, {perf_counter()-t:.3f}s')
