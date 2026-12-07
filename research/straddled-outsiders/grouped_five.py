"""Recognize a pivot straddling five axes, with two homogeneous parallel outsiders."""
from itertools import combinations


def grouped_five(shape):
    kinds, codes = shape.split('-')
    if len(kinds) != 6 or kinds.count('3') != 3:
        return False
    edges = {edge: int(code) // 2 for edge, code in zip(combinations(range(6), 2), codes)}
    for pivot, kind in enumerate(kinds):
        if kind == '3':
            continue
        outgoing = []
        homogeneous = []
        for other in range(6):
            if other == pivot:
                continue
            i, j = sorted((pivot, other))
            role = edges[i, j]
            if role == (1 if i == pivot else 2):
                outgoing.append(kinds[other])
            if role == 0:
                homogeneous.append(kinds[other])
        if (len(outgoing) == 4 and outgoing.count('3') == 3
                and len(homogeneous) == 1 and homogeneous[0] != '3'):
            return True
    return False
