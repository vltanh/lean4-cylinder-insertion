"""Verify the seven spanning templates for the graph of short foot chords."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

from replay_hulls import triangulations
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'four-antipodal'))
from inverse_graphs import canonical, decode

TEMPLATES = (4067601152, 4076196352, 4135170816, 4263984000,
             8387558400, 8387813376, 17045618688)


def angular_constants():
    threshold = F(153, 200)
    c, h = F(47, 100), 1 - threshold**2/2
    width_sine_squared = (2 - 2*c - threshold**2)/(1 - c*c)
    assert 1 - c < threshold and 1 + c > 2*h
    # The angular-cosine extrema needed in the proof occur at corners.
    for x, y, z in product((c, h), repeat=3):
        assert (z-x*y)**2 < (1-width_sine_squared)*(1-x*x)*(1-y*y)


def triangle_free_graphs():
    previous = {0}
    for n in range(2, 10):
        current = set()
        for code in previous:
            base = decode(code, n-1)
            min_degree = max(row.bit_count() for row in base)
            for neighbors in range(1 << (n-1)):
                degree = neighbors.bit_count()
                if degree < min_degree:
                    continue
                # Require an independent neighborhood and keep a maximum-degree new vertex.
                if any((neighbors & row) or row.bit_count() >= degree
                       for v, row in enumerate(base) if neighbors & (1 << v)):
                    continue
                rows = [row | (((neighbors >> i) & 1) << (n-1)) for i, row in enumerate(base)]
                current.add(canonical(rows + [neighbors]))
        previous = current
    return previous


def spans(host, pattern):
    order = []
    while len(order) < 9:
        def score(i):
            return sum((pattern[i] >> j) & 1 for j in order), pattern[i].bit_count()
        order.append(max((i for i in range(9) if i not in order), key=score))
    images = [-1] * 9
    domains = [sum(1 << i for i, row in enumerate(host) if row.bit_count() >= needed.bit_count())
               for needed in pattern]

    def place(k, unused):
        if k == 9:
            return True
        vertex = order[k]
        choices = domains[vertex] & unused
        for j in order[:k]:
            if pattern[vertex] & (1 << j):
                choices &= host[images[j]]
        while choices:
            bit = choices & -choices
            choices ^= bit
            images[vertex] = bit.bit_length()-1
            if place(k+1, unused ^ bit):
                return True
        return False
    return place(0, 511)


def hull_rows(faces):
    edges = {edge for face in faces for edge in combinations(face, 2)}
    return decode(sum(1 << (j*(j-1)//2+i) for i,j in edges), 9)


def main():
    angular_constants()
    hulls = [hull_rows(faces) for i, faces in enumerate(triangulations()) if i != 30]
    graphs = triangle_free_graphs()
    hosts = [decode(code, 9) for code in TEMPLATES]
    counts = []
    for word in graphs:
        rows = decode(word, 9)
        if max(row.bit_count() for row in rows) > 4 or word.bit_count() > 14:
            continue
        if any((a & b).bit_count() > 2 for a,b in combinations(rows, 2)):
            continue
        if not any(spans(hull, rows) for hull in hulls):
            continue
        assert any(spans(host, rows) for host in hosts)
        counts.append(word.bit_count())
    assert len(graphs) == 1897 and len(counts) == 808 and max(counts) == 13
    print('1897 triangle-free graphs; 808 pass the necessary tests; seven templates cover all 808.')
    print('Maximum short pairs:', max(counts), 'out of 36.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for replay.')
    main()
