"""Check the optimal three-tree covering size of the maximizing graph catalog."""
import csv
from itertools import combinations
from pathlib import Path
import sys

from optimality import tree_data, word
from verify import graph, tree_order, embeds

TEMPLATES = (1382162944, 22423027712, 2066743296)
WITNESSES = (6830163974, 34358689792, 31959310336,
             16267084884, 6915429024, 27865669632)


def spanning_words(adj):
    edges = [(i, j) for j in range(len(adj)) for i in adj[j] if i < j]
    words = set()
    for chosen in combinations(edges, len(adj)-1):
        result = tree_data(len(adj), chosen)
        if result is not None:
            tree, centers = result
            words.add(word(tree, centers, 0))
    return words


def check(path, count=None):
    with path.open() as source:
        rows = [tuple(map(int, row)) for row in csv.reader(source)]
    if count is None:
        count = len(rows)
        assert count in (600, 732)
    assert len(rows) == count and all(n == 9 for n, _, _ in rows)
    templates = [graph(9, t) for t in TEMPLATES]
    assert all(max(map(len, tree)) <= 4 for tree in templates)
    for _, mask, edges in rows:
        assert mask.bit_count() == edges
        target = graph(9, mask)
        assert any(embeds(t, 0, target, 0, *tree_order(t)) for t in templates)

    masks = {mask for _, mask, _ in rows}
    assert masks.issuperset(WITNESSES)
    required = [spanning_words(graph(9, w)) for w in WITNESSES]
    available = set.union(*required)
    for first in available:
        remaining = [choices for choices in required if first not in choices]
        assert remaining and not set.intersection(*remaining)
    print(f"Exactly three spanning-tree shapes suffice for all {count} graphs.")
    print("All three selected trees have maximum degree at most four.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    default = Path(__file__).resolve().parents[1]/'shared-contacts/cover.csv'
    if len(sys.argv) > 1:
        path = Path(sys.argv[1])
        check(path)
    else:
        check(default, 732)
        check(Path(__file__).with_name("wing_cover.csv"), 600)
