"""Enumerate inverse-conflict graphs for nine lines with distinct directions."""
import argparse
from collections import Counter
from itertools import combinations


def decode(code, size):
    rows = [0] * size
    for j in range(size):
        for i in range(j):
            if code & (1 << (j * (j - 1) // 2 + i)):
                rows[i] |= 1 << j
                rows[j] |= 1 << i
    return rows


def canonical(rows):
    """Use equitable partition refinement and individualization on color ties."""
    def canon(cells):
        while True:
            refined = []
            for cell in cells:
                by_key = {}
                for v in cell:
                    key = tuple(sum((rows[v] >> w) & 1 for w in group) for group in cells)
                    by_key.setdefault(key, []).append(v)
                refined.extend(by_key[key] for key in sorted(by_key))
            if len(refined) == len(cells):
                break
            cells = refined

        for index, cell in enumerate(cells):
            if len(cell) == 1:
                continue
            tried = []
            candidates = []
            for v in cell:
                # Swapping twins fixes every other vertex and preserves the graph.
                if any((rows[u] ^ rows[v]) & ~((1 << u) | (1 << v)) == 0 for u in tried):
                    continue
                tried.append(v)
                rest = [w for w in cell if w != v]
                candidates.append(canon(cells[:index] + [[v], rest] + cells[index + 1:]))
            return min(candidates)

        labels = [cell[0] for cell in cells]
        return sum(1 << (j * (j - 1) // 2 + i)
                   for j, v in enumerate(labels) for i, u in enumerate(labels[:j])
                   if rows[v] & (1 << u))

    return canon([list(range(len(rows)))])


def admissible_extension(rows):
    size = len(rows)
    last = size - 1
    full = (1 << size) - 1
    compatible = [full & ~(row | (1 << i)) for i, row in enumerate(rows)]
    neighbors = [i for i in range(last) if compatible[last] & (1 << i)]
    for i, j, k in combinations(neighbors, 3):
        if compatible[i] & (1 << j) and compatible[i] & compatible[j] & (1 << k):
            return False
    for j in range(size):
        for i in range(j):
            if compatible[i] & (1 << j) and (compatible[i] & compatible[j]).bit_count() >= 5:
                return False
    if size == 9:
        edge_count = sum(row.bit_count() for row in rows) // 2
        if not 10 <= edge_count <= 34:
            return False
        unions = [0] * (1 << size)
        for mask in range(1, 1 << size):
            other = mask & (mask - 1)
            vertex = (mask ^ other).bit_length() - 1
            unions[mask] = unions[other] | rows[vertex]
            if unions[mask].bit_count() < mask.bit_count():
                return False
    return True


def enumerate_graphs(cap):
    previous = {0}
    for size in range(2, 10):
        next_level = set()
        for code in previous:
            base = decode(code, size - 1)
            for neighbors in range(1 << (size - 1)):
                degree = neighbors.bit_count()
                if code.bit_count() + degree > cap:
                    continue
                rows = [row | (((neighbors >> i) & 1) << (size - 1))
                        for i, row in enumerate(base)] + [neighbors]
                if any(row.bit_count() > degree for row in rows[:-1]):
                    continue
                if admissible_extension(rows):
                    next_level.add(canonical(rows))
        previous = next_level
    return previous


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-conflicts', type=int, default=12, choices=range(37),
                        metavar='0..36')
    parser.add_argument('--masks', action='store_true', help='print each conflict graph mask')
    args = parser.parse_args()
    graphs = enumerate_graphs(args.max_conflicts)
    if args.masks:
        for graph in sorted(graphs):
            print(graph.bit_count(), graph)
    else:
        for conflicts, number in sorted(Counter(g.bit_count() for g in graphs).items()):
            print(f'{conflicts} conflicts: {number} graphs')
