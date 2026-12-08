"""Check the colored spanning-tree covers by direct subgraph embeddings."""
from collections import deque
from itertools import combinations
import csv
import json
from pathlib import Path
import sys


def graph(n, mask):
    if not 0 <= mask < 1 << (n * (n - 1) // 2):
        raise ValueError("edge mask out of range")
    adj = [set() for _ in range(n)]
    for j in range(n):
        for i in range(j):
            if mask >> (j * (j - 1) // 2 + i) & 1:
                adj[i].add(j)
                adj[j].add(i)
    return adj


def tree_order(adj):
    n = len(adj)
    if sum(map(len, adj)) != 2 * (n - 1):
        raise ValueError("edge count disagrees with a spanning tree")
    root = max(range(n), key=lambda i: len(adj[i]))
    order = [root]
    parent = {root: None}
    for i in order:
        for j in sorted(adj[i], key=lambda j: (-len(adj[j]), j)):
            if j not in parent:
                order.append(j)
                parent[j] = i
    if len(order) != n:
        raise ValueError("disconnected template")
    return order, parent


def embeds(tree, tree_color, skeleton, color, order, parent):
    n = len(tree)
    images = [None] * n

    def visit(k, used):
        if k == n:
            return True
        i = order[k]
        candidates = range(n) if k == 0 else skeleton[images[parent[i]]]
        for j in candidates:
            if used >> j & 1 or (tree_color >> i ^ color >> j) & 1:
                continue
            if len(tree[i]) > len(skeleton[j]):
                continue
            images[i] = j
            if visit(k + 1, used | 1 << j):
                return True
        return False

    return visit(0, 0)


def orbit_key(adj, color):
    """Canonicalize the marking under every color-blind automorphism."""
    n = len(adj)
    candidates = [[j for j in range(n) if len(adj[i]) == len(adj[j])]
                  for i in range(n)]
    order = sorted(range(n), key=lambda i: len(candidates[i]))
    images = [None] * n
    best = color

    def visit(k, used, moved):
        nonlocal best
        if k == n:
            best = min(best, moved)
            return
        i = order[k]
        for j in candidates[i]:
            if used >> j & 1:
                continue
            if any((h in adj[i]) != (images[h] in adj[j]) for h in order[:k]):
                continue
            images[i] = j
            visit(k + 1, used | 1 << j, moved | ((color >> i) & 1) << j)
    visit(0, 0, 0)
    return best


def check_catalog(template_path, skeleton_path):
    catalog = json.loads(template_path.read_text())
    rows = [tuple(map(int, row)) for row in csv.reader(skeleton_path.open())]
    expected = {6: 4, 7: 11, 8: 23, 9: 63}
    for kind, library in catalog.items():
        print(kind)
        for n in range(6, 10):
            entries = library[str(n)]
            ts = []
            charts = 0
            for c, mask in entries:
                assert c.bit_count() == 9 - n and 0 <= c < (1 << n)
                tree = graph(n, mask)
                ts.append((tree, c, *tree_order(tree)))
                charts += 1 << sum(len(tree[i])-1 for i in range(n) if c >> i & 1)
            marked_graphs = 0
            tested = 0
            cases = [graph(n, mask) for k, mask, _ in rows if k == n]
            assert len(cases) == expected[n]
            for skeleton in cases:
                orbit = set()
                for doubled in combinations(range(n), 9 - n):
                    color = sum(1 << i for i in doubled)
                    orbit.add(orbit_key(skeleton, color))
                    assert any(embeds(t, c, skeleton, color, order, parent)
                               for t, c, order, parent in ts), (n, doubled)
                    tested += 1
                marked_graphs += len(orbit)
            print(n, 'groups,', tested, 'markings verified,', marked_graphs,
                  'orbits,', len(ts), 'templates,', charts, 'charts')


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run with assertions enabled')
    here = Path(__file__).resolve().parent
    skeleton = Path(sys.argv[1]) if len(sys.argv) > 1 else (
        here.parents[1] / 'classification/contact_graphs/spanning_graphs.csv')
    check_catalog(here / 'templates.json', skeleton)
