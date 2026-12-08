"""Exhaustively check minimal cover sizes for the given colored-tree strategy."""
import csv
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

from verify import graph


def tree_data(n, edges):
    """Return a center-rooted traversal, or None if the n-1 edges fail to span."""
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    seen = {0}
    queue = [0]
    for i in queue:
        for j in adj[i]:
            if j not in seen:
                seen.add(j)
                queue.append(j)
    if len(queue) != n:
        return None
    degree = [len(z) for z in adj]
    leaves = [i for i in range(n) if degree[i] == 1]
    count = n
    while count > 2:
        count -= len(leaves)
        next_leaves = []
        for i in leaves:
            for j in adj[i]:
                degree[j] -= 1
                if degree[j] == 1:
                    next_leaves.append(j)
        leaves = next_leaves
    return adj, leaves


def word(adj, centers, color):
    def build(i, parent):
        children = sorted(build(j, i) for j in adj[i] if j != parent)
        a, b = ('[', ']') if color >> i & 1 else ('(', ')')
        return a + ''.join(children) + b
    if len(centers) == 1:
        return build(centers[0], -1)
    a, b = centers
    return '|'.join(sorted([build(a, b), build(b, a)]))


def incidences(n, skeletons):
    rows = set()
    weights = {}
    colors = [sum(1 << i for i in c) for c in combinations(range(n), 9-n)]
    for skeleton in skeletons:
        edges = [(i, j) for j in range(n) for i in skeleton[j] if i < j]
        possible = {c: set() for c in colors}
        for choice in combinations(edges, n-1):
            data = tree_data(n, choice)
            if data is None:
                continue
            adj, centers = data
            for c in colors:
                w = word(adj, centers, c)
                possible[c].add(w)
                wt = 1 << sum(len(adj[i])-1 for i in range(n) if c >> i & 1)
                assert weights.setdefault(w, wt) == wt
        rows.update(frozenset(opts) for opts in possible.values())
    return sorted(rows, key=lambda z: sorted(z)), weights


def affordable(options, wt, budget):
    """Branch on every way of covering an uncovered row."""
    covers = {w: sum(1 << j for j, opts in enumerate(options) if w in opts) for w in wt}
    keep = [w for w, a in covers.items() if not any(
        w != v and a & ~b == 0 and wt[v] <= wt[w]
        and (a != b or wt[v] < wt[w] or v < w) for v, b in covers.items())]
    rows = [{i for i, w in enumerate(keep) if w in opts} for opts in options]
    order = sorted(range(len(rows)), key=lambda j: len(rows[j]))

    @lru_cache(None)
    def visit(todo, cost):
        if not todo:
            return True
        if cost <= 0:
            return False
        bound = 0
        picked = set()
        best = None
        for j in order:
            if not todo >> j & 1:
                continue
            available = [i for i in rows[j] if wt[keep[i]] <= cost]
            if not available:
                return False
            if best is None or len(available) < len(best):
                best = available
            if picked.isdisjoint(rows[j]):
                picked.update(rows[j])
                bound += min(wt[keep[i]] for i in rows[j])
                if bound > cost:
                    return False
        return any(visit(todo & ~covers[keep[i]], cost-wt[keep[i]]) for i in best)

    return visit((1 << len(options))-1, budget)


def main(skeletons):
    source = [tuple(map(int, row)) for row in csv.reader(skeletons.open())]
    for n, low_trees, low_charts in [(6,6,26),(7,11,40),(8,9,17),(9,5,5)]:
        rows, weights = incidences(n, [graph(n,m) for k,m,_ in source if k==n])
        assert not affordable(rows, {w:1 for w in weights}, low_trees-1)
        assert not affordable(rows, weights, low_charts-1)
        print(n, 'groups,', len(weights), 'candidate colored trees;', 'at least',
              low_trees, 'templates, at least', low_charts, 'parent-foot charts', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    p = Path(sys.argv[1]) if len(sys.argv)>1 else (
        Path(__file__).resolve().parents[2]/'classification/contact_graphs/spanning_graphs.csv')
    main(p)
