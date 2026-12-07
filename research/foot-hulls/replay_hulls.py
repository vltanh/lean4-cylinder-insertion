"""Enumerate nine-vertex hulls and check rational realizations at the octagon chord bound."""
from collections import defaultdict, deque
from itertools import combinations, permutations
import json
from pathlib import Path


def edge_opposites(faces):
    opposites = defaultdict(list)
    for face in faces:
        for edge in combinations(face, 2):
            opposites[edge].append(next(k for k in face if k not in edge))
    assert all(len(pair) == 2 for pair in opposites.values())
    return opposites


def canonical(faces):
    """Encode the oriented triangulation from each ordered face, allowing both orientations."""
    opposites = edge_opposites(faces)
    encodings = []
    for face in faces:
        for root in permutations(face):
            labels = {v: i for i, v in enumerate(root)}
            reached = {face}
            pending = deque([root])
            while pending:
                a, b, c = pending.popleft()
                for x, y, previous in ((a, b, c), (b, c, a), (c, a, b)):
                    z = next(v for v in opposites[tuple(sorted((x, y)))] if v != previous)
                    adjacent = tuple(sorted((x, y, z)))
                    if adjacent in reached:
                        continue
                    labels.setdefault(z, len(labels))
                    reached.add(adjacent)
                    pending.append((y, x, z))
            assert len(reached) == len(faces)
            encodings.append(tuple(sorted(tuple(sorted(labels[v] for v in f)) for f in faces)))
    return min(encodings)


def triangulations():
    # Start with a heptagonal bipyramid. Wagner's flip theorem gives completeness.
    faces = tuple(sorted(tuple(sorted((a, i, (i + 1) % 7))) for a in (7, 8) for i in range(7)))
    start = canonical(faces)
    pending = [start]
    known = {start}
    tested = {start}
    while pending:
        faces = pending.pop()
        edge_map = edge_opposites(faces)
        for (a, b), (c, d) in edge_map.items():
            if tuple(sorted((c, d))) in edge_map:
                continue
            old = {tuple(sorted(f)) for f in ((a, b, c), (a, b, d))}
            new = {tuple(sorted(f)) for f in ((a, c, d), (b, c, d))}
            result = tuple(sorted((set(faces) - old) | new))
            if result in tested:
                continue
            tested.add(result)
            key = canonical(result)
            if key not in known:
                known.add(key)
                pending.append(key)
    return sorted(known)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def foot(q):
    a, b, c, d = q
    s = dot(q, q)
    p = (2*(b*c-a*d), a*a-b*b+c*c-d*d, 2*(a*b+c*d))
    assert s > 0 and dot(p, p) == s*s
    return p, s


def difference(p, q):
    x, a = p
    y, b = q
    return tuple(b*t - a*u for t, u in zip(x, y))


def strict_facets(points):
    facets = []
    for i, j, k in combinations(range(9), 3):
        n = cross(difference(points[j], points[i]), difference(points[k], points[i]))
        values = [dot(n, difference(points[v], points[i])) for v in range(9) if v not in (i, j, k)]
        assert all(values), 'control has four coplanar points'
        if min(values) > 0 or max(values) < 0:
            facets.append((i, j, k))
    assert len(facets) == 14
    return tuple(facets)


def verify_controls(types):
    witnesses = json.loads(Path(__file__).with_name('controls.json').read_text())
    assert set(map(int, witnesses)) == set(range(len(types))) - {30}
    for label, quaternions in witnesses.items():
        points = [foot(q) for q in quaternions]
        for p, q in combinations(points, 2):
            displacement = difference(p, q)
            denominator = (p[1] * q[1])**2
            complement = 2*denominator - dot(displacement, displacement)
            assert complement < 0 or complement**2 < 2*denominator**2
        assert canonical(strict_facets(points)) == types[int(label)]
    # Removing the tetrahedron S leaves three singleton vertices and the edge 01.
    s = {2, 3, 4, 8}
    edges = edge_opposites(types[30])
    assert all(e in edges for e in combinations(sorted(s), 2))
    assert {e for e in edges if s.isdisjoint(e)} == {(0, 1)}
    return len(witnesses)


if __name__ == '__main__':
    types = triangulations()
    assert len(types) == 50
    print(f'{len(types)} sphere triangulations; {verify_controls(types)} rational, strictly separated hull realizations')
