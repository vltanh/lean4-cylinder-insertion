"""Check integer directions against a fixed catalogue of all-skew restrictions."""
import itertools
import json
import subprocess
import tempfile
from collections import defaultdict
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUSLY_EXCLUDED = {0, 46, 165, 717, 972, 1023}

def subsets(n, k):
    return sorted(itertools.combinations(range(n), k), key=lambda v: sum(1 << j for j in v))

def determinant(p, q, r):
    return sum(p[i]*(q[(i+1)%3]*r[(i+2)%3] - q[(i+2)%3]*r[(i+1)%3]) for i in range(3))

def normalize(word, nbits):
    return word ^ ((1 << nbits)-1) if word & 1 else word

def face_data(directions):
    faces = {k: [] for k in (4, 5, 6)}
    signs = {t: determinant(*(directions[i] for i in t)) for t in subsets(9,3)}
    if not all(signs.values()):
        raise ValueError("Zero direction determinant")
    for k in faces:
        triples = subsets(k, 3)
        for face in itertools.combinations(range(9),k):
            negative = [signs[tuple(face[j] for j in tri)] < 0 for tri in triples]
            word = normalize(sum(int(x) << j for j,x in enumerate(negative)),len(triples))
            edges = list(itertools.combinations(face,2))
            # The archived chirality masks use colex order on pairs.
            indices = tuple(b*(b-1)//2+a for a,b in edges)
            switch = 0
            if k == 4:
                # Orient by the alternating cofactors of the four directions.
                flipped = [int(negative[3-j]) ^ (j & 1) for j in range(4)]
                switch = sum((flipped[i]^flipped[j]) << h for h,(i,j) in enumerate(itertools.combinations(range(4),2)))
            faces[k].append((word, indices, switch))
    return faces

def rotate_kernels(n, records, requested):
    # Each value is a set of crossing masks in lexicographic local edge order.
    edges = list(itertools.combinations(range(n),2))
    triples = subsets(n,3)
    triple_index = {v:j for j,v in enumerate(triples)}
    edge_index = {v:j for j,v in enumerate(edges)}
    full = (1 << len(edges))-1
    out = defaultdict(set)
    switches = []
    for s in range(0,1 << n,2):
        flip_edges = sum((((s >> i) ^ (s >> j)) & 1) << h for h,(i,j) in enumerate(edges))
        flip_triples = sum((((s >> i) ^ (s >> j) ^ (s >> k)) & 1) << h
                           for h,(i,j,k) in enumerate(triples))
        switches.append((flip_edges,flip_triples))
    # The complementary vertex switch negates every triple. Normalization
    # identifies this with the same word and leaves all crossing signs fixed.
    for perm in itertools.permutations(range(n)):
        p_edges = [edge_index[tuple(sorted((perm[i],perm[j])))] for i,j in edges]
        ordered = [(perm[i],perm[j],perm[k]) for i,j,k in triples]
        p_triples = [triple_index[tuple(sorted(t))] for t in ordered]
        parity = sum(((a>b) ^ (a>c) ^ (b>c)) << h for h,(a,b,c) in enumerate(ordered))
        for shape,word in records:
            crossing = sum(((shape >> j) & 1) << h for h,j in enumerate(p_edges))
            direction = parity ^ sum(((word >> j) & 1) << h for h,j in enumerate(p_triples))
            for f_edges,f_triples in switches:
                t = normalize(direction ^ f_triples,len(triples))
                if t in requested:
                    e = crossing ^ f_edges
                    out[t].add(e)
                    out[t].add(e ^ full)  # spatial reflection
    return out

def load_labels(root):
    with tempfile.TemporaryDirectory() as scratch:
        executable = Path(scratch)/"chiralities"
        subprocess.run(["c++","-O2","-std=c++17",root/"checkpoint/enumerate_chiralities.cpp","-o",executable],check=True)
        out = subprocess.check_output([executable,"--up-to-reflection"], text=True)
    labels = [int(line) for line in out.splitlines()]
    if len(labels) != 1024 or len(set(labels)) != 1024:
        raise ValueError("Invalid primary catalogue")
    return labels

def convex_data():
    # In both sizes only the ordinary and globally reversed orientations
    # of the Vandermonde vectors have every vertex on a spherical hull.
    for n in (8,9):
        def order_sign(i,j,k,s):
            return ((i>j) ^ (i>k) ^ (j>k) ^ ((s>>i)&1) ^ ((s>>j)&1) ^ ((s>>k)&1))
        candidates = []
        for s in range(1 << (n-1)):
            edges = [(i,j) for i in range(n) for j in range(n) if i != j
                     and all(not order_sign(i,j,k,s) for k in range(n) if k not in (i,j))]
            if len(edges) == n and len({i for i,j in edges}) == len({j for i,j in edges}) == n:
                candidates.append(s)
        if candidates != [0]:
            raise ValueError("Unexpected convex reorientation")

def convex_assignment(group, mask):
    signed = group["convex_order"]
    if any(type(k) is not int for k in signed) or sorted(map(abs,signed)) != list(range(1,10)):
        raise ValueError("Expected a signed permutation of the nine directions")
    ordered = sorted(range(9),key=lambda i: abs(signed[i]))
    for omitted in [-1,*range(9)]:
        boundary = [i for i in ordered if i != omitted]
        signs = []
        for i,j in zip(boundary,boundary[1:]+boundary[:1]):
            a,b = sorted((i,j))
            signs.append(((mask >> (b*(b-1)//2+a)) & 1) ^ (signed[i]<0) ^ (signed[j]<0))
        if len(set(signs)) != 2:
            raise ValueError("Monochromatic convex boundary")
    return [[1 if v>0 else -1,(abs(v)-1)*(1 if v>0 else -1),
             (abs(v)-1)**2*(1 if v>0 else -1)] for v in signed]


def verify(root):
    classes = load_labels(root)
    groups = json.loads((HERE/"skew-directions.json").read_text())
    covered = [label for group in groups for label in group["labels"]]
    if len(set(covered)) != 1018 or sorted(covered) != sorted(set(range(1024))-PREVIOUSLY_EXCLUDED):
        raise ValueError("The stored labels must partition all 1,018 cases")
    records = defaultdict(list)
    for shape,word in json.loads((HERE/"skew-restrictions.json").read_text()):
        types,edges = shape.split("-")
        n = len(types)
        if n not in (4,5,6) or types != "3"*n or len(edges) != comb(n,2) or set(edges)-{"0","1"}:
            raise ValueError("Invalid all-skew crossing signature")
        if type(word) is not int or not 0 <= word < (1 << comb(n,3)):
            raise ValueError("Invalid determinant word")
        records[n].append((int(edges[::-1],2),word))
    if {n:len(set(rs)) for n,rs in records.items()} != {4:1,5:10,6:59}:
        raise ValueError("Incomplete restriction list")
    convex_data()
    all_faces = []
    frame_labels = []
    for group in groups:
        us = group["directions"]
        if len(us) != 9 or any(len(u)!=3 or any(type(x) is not int for x in u) for u in us):
            raise ValueError("Expected nine integer vectors")
        all_faces.append(face_data(us))
        frame_labels.append(group["labels"])
        for label in group["labels"]:
            all_faces.append(face_data(convex_assignment(group,classes[label])))
            frame_labels.append([label])
    veto = {}
    for n in (4,5,6):
        needed = {w for faces in all_faces for w,indices,switch in faces[n]}
        veto[n] = rotate_kernels(n,records[n],needed)
    for labels,faces in zip(frame_labels,all_faces):
        for label in labels:
            mask = classes[label]
            for n,subs in faces.items():
                for word,indices,switch in subs:
                    e = sum(((mask >> j) & 1) << h for h,j in enumerate(indices))
                    if n == 4 and e ^ switch in (0,63):
                        raise ValueError(f"Four-direction projection excluded label {label}")
                    if e in veto[n][word]:
                        raise ValueError(f"Angular restriction excluded label {label}")
    print(f"{len(groups)} sets of integer directions cover all {len(covered)} open all-skew labels.")
    print("Every four-direction cofactor and all 70 listed angular restrictions passed on both choices.")
    print("One reoriented and permuted Vandermonde configuration works for every remaining label.")
    print("All eight- and nine-vertex convex boundary tests passed on that configuration.")

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,default=HERE.parents[1])
    verify(parser.parse_args().repository.resolve())
