"""Compute optimal construction orders from the two published all-skew graph catalogs."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def neighbors(graph, n):
    adjacent = [0] * n
    for j in range(n):
        for i in range(j):
            if graph >> (j*(j-1)//2+i) & 1:
                adjacent[i] |= 1 << j
                adjacent[j] |= 1 << i
    return adjacent


def construction(graph, n):
    adjacent = neighbors(graph, n)
    order = {1 << i: (0, (i,)) for i in range(n)}
    for mask in range(1, 1 << n):
        if mask not in order:
            continue
        gain, sequence = order[mask]
        for i, row in enumerate(adjacent):
            if mask >> i & 1:
                continue
            previous = (mask & row).bit_count()
            if not previous:
                continue
            entry = gain + (previous >= 2), sequence + (i,)
            following = mask | (1 << i)
            if following not in order or entry > order[following]:
                order[following] = entry
    gain, sequence = order[(1 << n)-1]
    completed = []
    for i in sequence:
        parents = [j for j in completed if adjacent[i] >> j & 1]
        yield i, parents
        completed.append(i)


def check(name, path, expected):
    census = Counter()
    records = []
    with path.open() as source:
        for raw in csv.reader(source):
            n, graph, edges = map(int, raw)
            if n != 9:
                continue
            assert graph.bit_count() == edges
            steps = list(construction(graph, n))
            assert sorted(i for i, _ in steps) == list(range(n))
            assert len(steps[0][1]) == 0
            assert all(1 <= len(parents) <= 2 for _, parents in steps[1:])
            assert sum(len(parents) for _, parents in steps) == edges
            gain = sum(len(parents) == 2 for _, parents in steps)
            census[gain] += 1
            records.append({'graph': graph, 'steps': steps})
    assert census == Counter(expected)
    print(name, 'graphs by number of two-parent steps:', sorted(census.items()))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--output', type=Path, help='write a machine-readable construction for every case')
    options = parser.parse_args()
    records = {
        'four-hub': check('Four or more hubs', options.root/'research/contact-trees/wing_cover.csv',
                          {4: 133, 5: 407, 6: 57, 7: 3}),
        'fixed': check('Fixed clearance', options.root/'classification/contact_graphs/spanning_graphs.csv',
                       {1: 1, 2: 7, 3: 27, 4: 24, 5: 3, 6: 1}),
        'maximizing': check('Maximizing representative', options.root/'research/shared-contacts/cover.csv',
                            {4: 155, 5: 511, 6: 62, 7: 4}),
    }
    if options.output:
        options.output.write_text(json.dumps(records, separators=(',', ':'))+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    main()
