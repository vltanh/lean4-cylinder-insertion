"""Check a spanning-tree cover across every parallel multiplicity of nine axes."""
from itertools import combinations
from math import prod
from pathlib import Path
import csv
import json
import sys

from verify import graph, tree_order


def embeds(tree, sizes, skeleton, actual, order, parent):
    n = len(tree)
    images = [None] * n

    def visit(k, used):
        if k == n:
            return True
        i = order[k]
        candidates = range(n) if k == 0 else skeleton[images[parent[i]]]
        for j in candidates:
            if used >> j & 1 or sizes[i] != actual[j] or len(tree[i]) > len(skeleton[j]):
                continue
            images[i] = j
            if visit(k + 1, used | 1 << j):
                return True
        return False

    return visit(0, 0)


def check(skeleton_path):
    here = Path(__file__).resolve().parent
    catalog = json.loads((here/'all_templates.json').read_text())
    rows = [tuple(map(int,row)) for row in csv.reader(skeleton_path.open())]
    expected = [1,1,3,4,11,23,63]
    totals = [0,0,0]
    done = set()
    for n in range(3,10):
        marks = [tuple(y-x for x,y in zip((0,)+cuts, cuts+(9,)))
                 for cuts in combinations(range(1,9), n-1)]
        trees = {}
        ntrees = ncharts = tested = 0
        for mark in marks:
            key = ''.join(map(str, sorted(mark, reverse=True)))
            if key in trees:
                continue
            done.add(key)
            entries = trees[key] = []
            for sizes, mask in catalog[key]:
                assert len(sizes) == n and sorted(sizes) == sorted(mark)
                t = graph(n,mask)
                entries.append((t, sizes, *tree_order(t)))
                ncharts += prod(sizes[i]**(len(t[i])-1) for i in range(n))
                ntrees += 1
        skeletons = [graph(n,m) for k,m,_ in rows if k == n]
        assert len(skeletons) == expected[n-3]
        for skeleton in skeletons:
            for mark in marks:
                key = ''.join(map(str, sorted(mark, reverse=True)))
                assert any(embeds(t,s,skeleton,mark,o,p) for t,s,o,p in trees[key]), (n,mark)
                tested += 1
        totals = [a+b for a,b in zip(totals, (tested,ntrees,ncharts))]
        print(n, 'classes,', tested, 'markings verified,', ntrees, 'trees,', ncharts, 'charts')
    assert done == set(catalog) and totals == [1073,89,238]
    print('Verified', len(done), 'multiplicity partitions with at least three direction classes.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    s = Path(sys.argv[1]) if len(sys.argv)>1 else (
        Path(__file__).resolve().parents[2]/'classification/contact_graphs/spanning_graphs.csv')
    check(s)
