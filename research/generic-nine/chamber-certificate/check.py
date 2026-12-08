"""Replay six-direction angular exclusions and match archived determinant orders."""

import argparse
import csv
from hashlib import sha256
from itertools import combinations, permutations
import json
from multiprocessing import Pool
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE_DIGEST = "f148ecc32d1e4441d43c7bb743ba3062fc75283ec647ca456fd5aa6c352acbc7"
MASK_DIGEST = "86b1ce364d1237685149f6de96ca31d60c7e07dbef3e38dbd53bde9aed37ff75"
EDGES = tuple(combinations(range(6), 2))


def triples(n):
    return sorted(combinations(range(n), 3), key=lambda t: sum(1 << i for i in t))


TRIPLES = triples(6)
EDGE_ID = {e: i for i, e in enumerate(EDGES)}
TRIPLE_ID = {t: i for i, t in enumerate(TRIPLES)}
# The first axis keeps its orientation. The other five switches are uniquely
# determined by making the signs of the five incident edges positive.
SWITCHES = []
for mask in range(32):
    neg = [0, *(mask >> i & 1 for i in range(5))]
    edge_flip = sum((neg[i] ^ neg[j]) << k for k, (i, j) in enumerate(EDGES))
    triple_flip = sum((neg[i] ^ neg[j] ^ neg[l]) << k for k, (i, j, l) in enumerate(TRIPLES))
    SWITCHES.append((edge_flip, triple_flip))


def checked_read(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected input digest for {path}")
    return data


def normal_form(edges, word):
    edge_flip, triple_flip = SWITCHES[edges & 31]
    edges ^= edge_flip
    word ^= triple_flip
    if word & 1:
        word ^= (1 << 20) - 1  # Reversing every direction preserves all pair signs.
    return edges, word


def permute_bits(bits, indices):
    return sum(((bits >> i) & 1) << k for k, i in enumerate(indices))


def orbit_table(kernels):
    table = {}
    for perm in permutations(range(6)):
        edges = [EDGE_ID[tuple(sorted((perm[i], perm[j])))] for i, j in EDGES]
        oriented = [tuple(perm[i] for i in t) for t in TRIPLES]
        triple_perm = [TRIPLE_ID[tuple(sorted(t))] for t in oriented]
        parity = sum(((i > j) ^ (i > k) ^ (j > k)) << l
                     for l, (i, j, k) in enumerate(oriented))
        edge_images = {}
        for index, (shape, word) in enumerate(kernels):
            if shape not in edge_images:
                edge_images[shape] = permute_bits(int(shape.split("-")[1][::-1], 2), edges)
            image = parity ^ permute_bits(word, triple_perm)
            for mirror in (0, (1 << 15) - 1):
                key = normal_form(edge_images[shape] ^ mirror, image)
                previous = table.setdefault(key, index)
                if previous != index:
                    raise ValueError("Duplicate exclusion orbit in certificate")
    return table


def determinant(a, b, c):
    return sum(a[i] * (b[(i+1) % 3] * c[(i+2) % 3] - b[(i+2) % 3] * c[(i+1) % 3])
               for i in range(3))


def signed_conic(entries):
    if sorted(map(abs, entries)) != list(range(1, 10)):
        raise ValueError("Invalid signed conic order")
    points = []
    for entry in entries:
        x = abs(entry) - 1
        s = 1 if entry > 0 else -1
        points.append((s, s*x, s*x*x))
    return points


def faces9():
    triple_id = {t: i for i, t in enumerate(triples(9))}
    data = []
    for face in combinations(range(9), 6):
        edges = [face[j] * (face[j]-1) // 2 + face[i] for i, j in EDGES]
        pick = [triple_id[tuple(face[i] for i in t)] for t in TRIPLES]
        data.append((face, edges, pick))
    return data


def first_exclusion(masks, frames, table, faces, kernels):
    if len(frames) != 9 or any(len(v) != 3 or any(type(x) is not int for x in v) for v in frames):
        raise ValueError("Expected nine integer direction triples")
    dets = [determinant(*(frames[i] for i in t)) for t in triples(9)]
    if 0 in dets:
        raise ValueError("Dependent archived directions")
    word = sum(int(x < 0) << i for i, x in enumerate(dets))
    for face, edges, pick in faces:
        e, t = permute_bits(masks, edges), permute_bits(word, pick)
        idx = table.get(normal_form(e, t))
        if idx is not None:
            shape, w = kernels[idx]
            return " ".join(map(str, face)), shape, w
    return "", "", ""


def replay(item):
    root, shape, word = item
    geo = root / "classification" / "geometry"
    sys.path[:0] = [str(geo / "two_pairs" / "angular7"), str(geo / "three_pairs")]
    from angles import formula
    from z3replay import solve
    if solve(formula(shape, word)) != "unsat":
        raise ValueError(f"Angular exclusion failed: {shape}, {word}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="pinned PR #4 skew-directions.json")
    parser.add_argument("--root", type=Path, default=HERE.parents[2], help="PR #6 repository root")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--table", type=Path, help="write a CSV with one row per class")
    parser.add_argument("--all-orders", action="store_true",
                        help="also replay the nine-axis tests and the common-normal cut")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    with (HERE / "kernels.csv").open() as f:
        kernels = [(s, int(w)) for s, w in csv.reader(f)]
    if len(set(kernels)) != 201 or len(kernels) != 201:
        raise ValueError("Expected 201 distinct local kernels")
    for shape, word in kernels:
        types, bits = shape.split("-")
        if types != "333333" or len(bits) != 15 or set(bits) - {"0", "1"} or not 0 <= word < 1 << 20:
            raise ValueError("Invalid local kernel")
    masks = list(map(int, checked_read(args.root / "classification/chirality/mirror-classes.txt", MASK_DIGEST).splitlines()))
    groups = json.loads(checked_read(args.archive, ARCHIVE_DIGEST))
    with Pool(args.workers) as pool:
        list(pool.imap_unordered(replay, [(args.root.resolve(), s, w) for s, w in kernels]))
    table = orbit_table(kernels)
    faces = faces9()
    results = {}
    for group in groups:
        for label in group["labels"]:
            if label in results:
                raise ValueError("Duplicated archived class")
            results[label] = [first_exclusion(masks[label], frames, table, faces, kernels)
                              for frames in (group["directions"], signed_conic(group["convex_order"]))]
    expected = set(range(1024)) - {0, 46, 165, 717, 972, 1023}
    if results.keys() != expected:
        raise ValueError("Incomplete archived class list")
    stored = {i for i, (s, c) in results.items() if s[0]}
    conic = {i for i, (s, c) in results.items() if c[0]}
    if (len(stored), len(conic), len(stored & conic), len(stored | conic)) != (530, 858, 475, 913):
        raise ValueError("Unexpected coverage")
    methods = {}
    if args.all_orders:
        from check_full_orders import check_orders
        from check_conic70 import verify

        extra = check_orders(args.archive, args.root, args.workers)
        shared = verify(args.archive, args.root.resolve())
        methods.update({("integer", i): "six-axis" for i in stored})
        methods.update({("conic", i): "six-axis" for i in conic})
        if set(methods) & extra or shared & (set(methods) | extra):
            raise ValueError("Overlapping certificate inventories")
        methods.update({key: "nine-axis" for key in extra})
        methods.update({key: "common-normal" for key in shared})
        integer_labels = {i for family, i in methods if family == "integer"}
        conic_labels = {i for family, i in methods if family == "conic"}
        if (len(integer_labels), expected - conic_labels, integer_labels | conic_labels) != (
                935, {874}, expected):
            raise ValueError("Unexpected combined coverage")
        with (HERE / "coverage.csv").open() as f:
            published = list(csv.reader(f))
        computed = [["class", "integer_order", "conic_order"]] + [
            [str(i), methods.get(("integer", i), ""), methods.get(("conic", i), "")]
            for i in sorted(expected)]
        if published != computed:
            raise ValueError("Published per-class coverage differs from the replay")
        print(f"All checks: {len(methods)} labelled orders, including 935 integer and 1,017 conic.")
        print("At least one order in each of the 1,018 sign classes; both in 934.")
    if args.table:
        with args.table.open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["class", "stored_face", "stored_shape", "stored_word",
                             "conic_face", "conic_shape", "conic_word"]
                            + (["integer_proof", "conic_proof"] if args.all_orders else []))
            for label, (s, c) in sorted(results.items()):
                row = [label, *s, *c]
                if args.all_orders:
                    row.extend(methods.get((family, label), "") for family in ("integer", "conic"))
                writer.writerow(row)
    print("201 local angular systems are UNSAT.")
    print("Stored 530, conic 858, both 475, either 913, neither 105.")
    print("Class 770 (stored, conic):", results[770])


if __name__ == "__main__":
    main()
