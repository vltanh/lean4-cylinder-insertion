from collections import Counter
from orders import O, VERTEX_ACTIONS, strict_extremum_at_some_endpoint

four_level_orbits = set()
for order in sorted(O):
    histogram = Counter()
    for mask in range(32):
        levels_by_rank = [0]
        for j in range(5):
            levels_by_rank.append(levels_by_rank[-1] + ((mask >> j) & 1))
        x = dict(zip(order, levels_by_rank))
        if not all(strict_extremum_at_some_endpoint(x, edge) for edge in range(6)):
            continue
        nlevels = levels_by_rank[-1] + 1
        histogram[nlevels] += 1
        if nlevels == 4:
            four_level_orbits.add(min(tuple((3 - x[k]) if reverse else x[k] for k in action)
                                      for action in VERTEX_ACTIONS for reverse in (0, 1)))
    assert min(histogram) >= 4
    print(order, dict(sorted(histogram.items())))
assert four_level_orbits == {(0, 0, 2, 3, 1, 3), (0, 0, 2, 2, 1, 3), (0, 1, 2, 2, 1, 3)}
print('Four-level rank tuples:', sorted(four_level_orbits))
