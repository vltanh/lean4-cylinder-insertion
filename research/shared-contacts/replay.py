"""Rebuild the tube-trace and contact-graph certificates and compare the covers."""
import csv
import subprocess
import tempfile
from collections import Counter
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ARCHIVE = ROOT / 'classification/contact_graphs'
OLD = ROOT / 'research/contact-cover'


def adjacency(mask):
    neighbors = [set() for _ in range(9)]
    for j in range(9):
        for i in range(j):
            if mask >> (j*(j-1)//2+i) & 1:
                neighbors[i].add(j)
                neighbors[j].add(i)
    return neighbors


def old_assignment_survives(graph, support, nonturn):
    edges, positive = adjacency(graph), adjacency(support)
    low = {i for i in range(9) if len(positive[i]) == 2}
    turning = {i for i in low if not (nonturn >> i & 1)}
    if any(len(a & b & low) >= 2 for a, b in combinations(positive, 2)):
        return False
    if any(len(a & turning) >= 4 for a in positive):
        return False
    for c in low - turning:
        # Delete c's two support edges. Search from c for all remaining axes.
        seen, stack = {c}, [c]
        while stack:
            i = stack.pop()
            new = edges[i] - seen
            if i == c:
                new -= positive[c]
            seen.update(new)
            stack.extend(new)
        if len(seen) != 9:
            return False
    return True


def main():
    flags = ['g++', '-O3', '-std=c++17', '-Wall', '-Wextra',
             '-fsanitize=undefined', '-fno-sanitize-recover=undefined']
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        for name, path in [('trace', HERE/'check.cpp'), ('ears', ARCHIVE/'ears.cpp'),
                           ('cover', HERE/'cover.cpp')]:
            subprocess.run([*flags, path, '-o', work/name], check=True)
        subprocess.run([work/'trace'], check=True)
        ears = subprocess.check_output([work/'ears'])
        if ears != (ARCHIVE/'spanning_graphs.csv').read_bytes():
            raise ValueError('Initial spanning graph census differs')
        result = subprocess.check_output([work/'cover'], input=ears)
    if result != (HERE/'cover.csv').read_bytes():
        raise ValueError('New contact cover differs')
    census = Counter(int(row[2]) for row in csv.reader(result.decode().splitlines()))
    with (OLD/'minimal_assignments.csv').open() as source:
        rows = [tuple(map(int, row.values())) for row in csv.DictReader(source)]
    survivors = [row for row in rows if old_assignment_survives(*row)]
    print('Old assignments:', len(rows), 'surviving:', len(survivors))
    print('Old exact contact graphs with surviving assignments:', len({x[0] for x in survivors}))
    print('New cover by edge count:', sorted(census.items()))


if __name__ == '__main__':
    main()
