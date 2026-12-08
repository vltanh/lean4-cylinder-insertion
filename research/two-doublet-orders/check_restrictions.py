"""Check seven-direction orders containing excluded five-direction restrictions."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "two-doublet-coverage"))
from replay import check_kernel


# Label, seven-direction shape, determinant word, retained direction indices.
ORDERS = (
    (181, "1233333-200002022320101111100", 11980249619, (0, 1, 2, 5, 6)),
    (187, "1233333-200022023021101010110", 3732113802, (0, 1, 2, 5, 6)),
    (187, "1233333-200022023021101010110", 3732113806, (0, 1, 2, 5, 6)),
    (898, "1233333-200002022320101011100", 11980249747, (0, 1, 2, 5, 6)),
    (898, "1233333-200002022320101011100", 11980315283, (0, 1, 2, 5, 6)),
)


def restrict(shape, word, retained):
    kinds, codes = shape.split("-")
    groups = range(len(kinds))
    edges = dict(zip(combinations(groups, 2), codes))
    small_shape = "".join(kinds[i] for i in retained) + "-" + "".join(
        edges[pair] for pair in combinations(retained, 2)
    )
    # The chirotope stores triple signs in increasing support-mask order.
    triples = sorted(combinations(groups, 3), key=lambda tri: sum(1 << i for i in tri))
    positions = [i for i, tri in enumerate(triples) if all(j in retained for j in tri)]
    small_word = sum(((word >> old) & 1) << new for new, old in enumerate(positions))
    # Reversing all line directions preserves each pair sign and flips every determinant.
    complement = small_word ^ ((1 << len(positions)) - 1)
    return small_shape, min(small_word, complement)


if __name__ == "__main__":
    checked = set()
    for label, shape, word, retained in ORDERS:
        local = restrict(shape, word, retained)
        if local not in checked:
            check_kernel((*local, "SO", 0))
            checked.add(local)
        print(f"Excluded label {label} order {word} by {local[0]} {local[1]}", flush=True)
