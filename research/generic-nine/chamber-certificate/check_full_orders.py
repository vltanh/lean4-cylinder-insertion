"""Verify additional archived nine-direction orders using signed angular offsets."""

import argparse
import csv
from itertools import combinations
import json
from multiprocessing import Pool
from pathlib import Path
import sys

from check import ARCHIVE_DIGEST, MASK_DIGEST, checked_read, determinant, signed_conic, triples

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations(range(9), 2))
TRIPLES = triples(9)


def angular_formula(mask, word, strict=True, timeout=0):
    from angular import WEIGHTS
    from sectors import frame

    signs = {(i, j): (mask >> (j*(j-1)//2 + i)) & 1 for i, j in PAIRS}
    shape = "333333333-" + "".join(str(signs[pair]) for pair in PAIRS)
    _, orders = frame(shape, word)
    lines = ["(set-logic QF_LRA)", f"(set-option :timeout {timeout})"]

    def variable(name, sort="Real"):
        lines.append(f"(declare-const {name} {sort})")
        return name

    def require(expression):
        lines.append(f"(assert {expression})")

    def angle(i, j, k):
        a, sign_a = orders[i][j]
        b, sign_b = orders[i][k]
        low, high = sorted((a, b))
        gap = f"(- z{i}_{high} z{i}_{low})"
        return gap if sign_a == sign_b else f"(- 180 {gap})"

    order = "<" if strict else "<="
    for i in range(9):
        for k in range(8):
            z = variable(f"z{i}_{k}")
            require(f"({order} z{i}_{k-1} {z} 180)" if k else f"(= {z} 0)")

        targets = sorted((rank, ray_sign * (-1)**signs[tuple(sorted((i, j)))], j)
                         for j, (rank, ray_sign) in orders[i].items())
        _, first_sign, first_neighbor = targets[0]
        reference = variable(f"r{i}")
        require(f"(<= (- 104) {reference} 104)")
        previous_cut = None
        for rank, sign, j in sorted(targets, key=lambda target: (target[1] != first_sign, target[0])):
            if j == first_neighbor:
                offset = reference
            else:
                half_turn = 0 if sign == first_sign else 180
                cut = variable(f"c{i}_{j}", "Bool")
                offset = variable(f"g{i}_{j}")
                unwrapped = f"(+ {reference} {half_turn} z{i}_{rank})"
                require(f"(= {offset} (- {unwrapped} (ite {cut} 360 0)))")
                if previous_cut is not None:
                    require(f"(=> {previous_cut} {cut})")
                previous_cut = cut
            bearing = variable(f"a{i}_{j}")
            require(f"(<= {offset} {bearing} 104)")
            require(f"(<= (- {offset}) {bearing})")

    for i, j in PAIRS:
        for k, l, cap in WEIGHTS:
            require(f"(<= (+ (* {k} a{i}_{j}) (* {l} a{j}_{i})) {cap})")
    for i, j, k in combinations(range(9), 3):
        a, b, c = angle(i, j, k), angle(j, i, k), angle(k, i, j)
        excess = ">" if strict else ">="
        require(f"({excess} (+ {a} {b} {c}) 180)")
        for p, q, r in ((a, b, c), (b, c, a), (c, a, b)):
            require(f"({order} (- (+ {p} {q}) {r}) 180)")
    return "\n".join([*lines, "(check-sat)"])


def input_words(archive, root):
    masks = list(map(int, checked_read(root / "classification/chirality/mirror-classes.txt",
                                      MASK_DIGEST).split()))
    groups = json.loads(checked_read(archive, ARCHIVE_DIGEST))
    words = {}
    for group in groups:
        for family, points in (("integer", group["directions"]),
                               ("conic", signed_conic(group["convex_order"]))):
            dets = [determinant(*(points[i] for i in triple)) for triple in TRIPLES]
            if any(d == 0 for d in dets):
                raise ValueError("Dependent directions in archived frame")
            word = sum((d < 0) << j for j, d in enumerate(dets))
            for label in group["labels"]:
                words[family, label] = masks[label], word
    return words


def set_imports(root):
    geometry = root / "classification/geometry"
    sys.path[:0] = [str(geometry / "two_pairs/angular7"), str(geometry / "three_pairs")]


def replay(item):
    from z3replay import solve
    family, label, mask, word, strict = item
    result = solve(angular_formula(mask, word, strict))
    if result != "unsat":
        raise ValueError(f"{family} order in class {label} returned {result}")


def check_orders(archive, root, workers):
    words = input_words(archive, root)
    tasks = []
    seen = set()
    with (HERE / "full-orders.csv").open() as f:
        for row in csv.DictReader(f):
            key = row["family"], int(row["class"])
            if key not in words or key in seen or row["triangles"] not in {"strict", "weak"}:
                raise ValueError(f"Invalid certificate row {row}")
            seen.add(key)
            tasks.append((*key, *words[key], row["triangles"] == "strict"))
    integer = sum(family == "integer" for family, _ in seen)
    conic = sum(family == "conic" for family, _ in seen)
    if (integer, conic) != (403, 158):
        raise ValueError("Incomplete nine-axis certificate list")
    with Pool(workers, initializer=set_imports, initargs=(root.resolve(),)) as pool:
        for _ in pool.imap_unordered(replay, tasks):
            pass
    print(f"Verified {len(tasks)} nine-axis angular exclusions.")
    return seen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="pinned PR #4 skew-directions.json")
    parser.add_argument("--root", type=Path, default=HERE.parents[2], help="PR #6 repository root")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    check_orders(args.archive, args.root, args.workers)


if __name__ == "__main__":
    main()
