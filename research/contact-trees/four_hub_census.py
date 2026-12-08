"""Canonicalize four-hub support types after recording all old admissible assignments."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, permutations


def support_key(mask, turning):
    adjacent = [set() for _ in range(9)]
    for b in range(9):
        for a in range(b):
            if mask >> (b*(b-1)//2+a) & 1:
                adjacent[a].add(b)
                adjacent[b].add(a)
    hubs = [i for i, neighbors in enumerate(adjacent) if len(neighbors) >= 3]
    if len(hubs) != 4:
        return None
    low = {i for i, neighbors in enumerate(adjacent) if len(neighbors) == 2}

    def encode(order):
        relations = []
        for a,b in combinations(order,2):
            label = 'd' if b in adjacent[a] else ''
            shared = low & adjacent[a] & adjacent[b]
            assert len(shared) <= 1
            for i in shared:
                label += 't' if turning >> i & 1 else 'n'
            relations.append(label or '-')
        return tuple(relations)

    return min(encode(order) for order in permutations(hubs))


def summarize(name, data):
    types = Counter()
    by_graph = defaultdict(set)
    for mask, support, turning in csv.reader(data.splitlines()):
        pattern = support_key(int(support), int(turning))
        by_graph[int(mask)].add(pattern)
        if pattern is not None:
            types[pattern] += 1
    target = ('d','d','d','d','d','t')
    exclusive = sum(s == {target} for s in by_graph.values())
    assert types[target] == max(types.values())
    print(f'{name}: {len(by_graph)} viable exact masks, {sum(types.values())} four-hub '
          f'assignments, {len(types)} decorated types. Subdivided tetrahedron '
          f'{types[target]} assignments, {exclusive} exclusive exact masks.')
