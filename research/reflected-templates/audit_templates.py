"""Replay the sign-orbit census and test containment in a rational reference packing."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

EDGES = [(i, j) for j in range(9) for i in range(j)]

def adjacency(word):
    rows = [0] * 9
    for i, (a, b) in enumerate(EDGES):
        if word >> i & 1:
            rows[a] |= 1 << b
            rows[b] |= 1 << a
    return rows

def maps_to(source, target, same_degrees=False):
    order = []
    while len(order) < 9:
        choices = set(range(9)) - set(order)
        def score(v):
            return sum(source[v] >> old & 1 for old in order), source[v].bit_count()
        order.append(max(choices, key=score))
    mapping = [-1] * 9
    def visit(depth, remaining):
        if depth == 9:
            yield tuple(mapping)
            return
        v = order[depth]
        options = remaining
        for u in order[:depth]:
            if source[u] >> v & 1:
                options &= target[mapping[u]]
        while options:
            bit = options & -options
            options ^= bit
            w = bit.bit_length()-1
            if target[w].bit_count() < source[v].bit_count():
                continue
            if same_degrees and target[w].bit_count() != source[v].bit_count():
                continue
            mapping[v] = w
            yield from visit(depth + 1, remaining ^ bit)
    yield from visit(0, 511)

def sign_orbits(word):
    rows = adjacency(word)
    edges = [edge for i, edge in enumerate(EDGES) if word >> i & 1]
    tree_edges = []
    seen = set()
    for vertex in range(9):
        if vertex in seen:
            continue
        seen.add(vertex)
        queue = [vertex]
        for u in queue:
            for v in range(9):
                if v not in seen and rows[u] >> v & 1:
                    tree_edges.append((u, v))
                    seen.add(v)
                    queue.append(v)
    index = {e: i for i, e in enumerate(edges)}
    def pos(u, v):
        return index[tuple(sorted((u,v)))]
    tree = [(u,v,pos(u,v)) for u,v in tree_edges]
    pivot = {i for _,_,i in tree}
    other = [(u,v,i) for i,(u,v) in enumerate(edges) if i not in pivot]
    def normalize(code):
        signs = [0]*9
        for u,v,i in tree:
            signs[v] = signs[u] ^ (code >> i & 1)
        return sum((((code >> i & 1) ^ signs[u] ^ signs[v])) << j
                   for j,(u,v,i) in enumerate(other))
    ones = (1<<len(edges))-1
    mirror = normalize(ones)
    assert mirror  # A triangle survives, so inversion acts nontrivially.
    transforms = {tuple(pos(m[u],m[v]) for u,v,_ in other)
                  for m in maps_to(rows, rows, same_degrees=True)}
    codes = set(range(1<<len(other)))
    count = 0
    while codes:
        s = min(codes)
        orbit = set()
        for m in transforms:
            moved = sum(1<<i for j,i in enumerate(m) if s>>j&1)
            e = normalize(moved)
            orbit.add(e)
            orbit.add(e ^ mirror)
        assert orbit <= codes
        codes -= orbit
        count += 1
    return count

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--witness',type=Path,help='Packing JSON alongside the repository packing-witness/verify.py')
    ap.add_argument('--templates',type=Path,default=Path(__file__).with_name('templates.txt'))
    args=ap.parse_args()
    templates = [int(row.split()[1]) for row in args.templates.read_text().splitlines()]
    signed=Counter()
    for w in templates:
        signed[w.bit_count()] += sign_orbits(w)
    print('sign orbits by edge count',sorted(signed.items()),'total',sum(signed.values()))
    if args.witness:
        sys.path.insert(0,str(args.witness.resolve().parent))
        from verify import frame, squared_distance
        frames=[frame(q) for q in json.loads(args.witness.read_text())['quaternions']]
        reflected=[(tuple(-p_i for p_i in p),u) for p,u in frames]
        word=sum(1<<k for k,(i,j) in enumerate(EDGES)
                 if squared_distance(frames[i],reflected[j]) < Fraction(9,16))
        rows=adjacency(word)
        hit=[w for w in templates if next(maps_to(adjacency(w),rows),None) is not None]
        print('witness strict inverse graph',word,'edges',word.bit_count())
        print('contained by edge count',sorted(Counter(w.bit_count() for w in hit).items()))
        print('absent',sorted(set(templates)-set(hit)))

if __name__=='__main__':
    main()
