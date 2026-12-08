"""Certify the complete orthogonal symmetry group of the isolated nine-axis packing."""
from itertools import permutations
import json
from pathlib import Path

from check import Interval, UNIT, check, isolate_root
from critical import distance, layout

PERMUTATION = (2, 7, 0, 4, 3, 6, 5, 1, 8)
REVERSED = {0, 2, 5, 6, 8}


def product(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conjugate(q):
    a, b, c, d = q
    return (a, -b, -c, -d)


def reverse(q):
    # Right multiplication by j fixes the foot e_y and reverses e_z.
    a, b, c, d = q
    return (-c, -d, a, b)


def foot_numerator(q):
    # The second column of the rotation matrix times the positive squared norm.
    a, b, c, d = q
    return (2*(b*c-a*d), a*a-b*b+c*c-d*d, 2*(c*d+a*b))


def verify_symmetry():
    check()
    data = json.loads(Path(__file__).with_name("center.json").read_text())
    pivots = data["pivots"]
    edges = [tuple(e) for e in data["contacts"]]
    chart = layout(pivots)
    center = [Interval.rational(v, data["scale"]) for v in data["center"]]
    box = isolate_root(center, chart, edges, 96)
    frames = [[Interval.lift(int(i != 0 or k in (0, 2))) if j is None else box[j]
               for k, j in enumerate(row)] for i, row in enumerate(chart)]

    def edge_image(p, e):
        return tuple(sorted((p[e[0]], p[e[1]])))

    assert all(PERMUTATION[PERMUTATION[i]] == i for i in range(9))
    assert all((i in REVERSED) == (PERMUTATION[i] in REVERSED) for i in range(9))
    assert {edge_image(PERMUTATION, e) for e in edges} == set(edges)
    permuted = [reverse(frames[j]) if i in REVERSED else frames[j]
                for i, j in enumerate(PERMUTATION)]
    rotation = product(frames[0], conjugate(permuted[0]))
    image = [None]*24
    for i in range(1, 9):
        q = product(rotation, permuted[i])
        for k, j in enumerate(chart[i]):
            if j is not None:
                image[j] = q[k]/q[pivots[i]]
    image.append(box[24])
    image.extend(box[25+edges.index(edge_image(PERMUTATION, e))] for e in edges)
    # Every image lies in the radius 2^-76 ball around the exact rational center.
    radius = UNIT >> 76
    assert all(v.lo >= c.hi-radius and v.hi <= c.lo+radius for v, c in zip(image, center))

    # Rule out all other permutations of the contact graph, including reflections.
    edge_set = set(edges)
    probe = (5, 6)
    target = distance(box, chart, *probe)[1].v
    surviving = set()
    graph_count = 0
    for p in permutations(range(9)):
        if any(edge_image(p, e) not in edge_set for e in edges):
            continue
        graph_count += 1
        candidate = distance(box, chart, *edge_image(p, probe))[1].v
        if max(candidate.lo, target.lo) <= min(candidate.hi, target.hi):
            surviving.add(p)
    assert graph_count == 4
    assert surviving == {tuple(range(9)), PERMUTATION}

    # The fixed anchor has foot e_y, so this minor tests independence of feet 0,1,2.
    a, _, c = foot_numerator(frames[1])
    d, _, f = foot_numerator(frames[2])
    minor = a*f-c*d
    assert minor.lo > 0 or minor.hi < 0
    print("Verified the full sphere-preserving symmetry group has order two.")
    print("The half-turn exchanges (0,2), (1,7), (3,4), (5,6) and fixes line 8.")


if __name__ == "__main__":
    verify_symmetry()
