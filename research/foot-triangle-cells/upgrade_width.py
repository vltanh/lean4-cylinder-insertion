"""Infer a wider parallel pair from its signed common normals."""
from itertools import combinations


def upgrade(shape, word):
    from star import frame

    kinds, codes = shape.split('-')
    edges = list(combinations(range(len(kinds)), 2))
    updated = list(kinds)
    half = len(kinds) - 1
    _, orders = frame(shape, word)
    for group, kind in enumerate(kinds):
        if kind not in '01':
            continue
        rays = set()
        for neighbor in range(len(kinds)):
            if neighbor == group:
                continue
            side = 1 if group < neighbor else 2
            edge = edges.index(tuple(sorted((group, neighbor))))
            outer, flip = divmod(int(codes[edge]), 2)
            if outer == side:
                continue
            rank, orientation = orders[group][neighbor]
            sign = (1 - 2*flip) * orientation
            ray = rank + (half if sign < 0 else 0)
            rays.add(ray)
            if outer:
                # The two feet of the outside doublet require opposite rays.
                rays.add((ray + half) % (2*half))
        semicircle = any(all((ray - start) % (2*half) < half for ray in rays)
                         for start in rays)
        if rays and not semicircle:
            updated[group] = '2'
    return ''.join(updated) + '-' + codes
