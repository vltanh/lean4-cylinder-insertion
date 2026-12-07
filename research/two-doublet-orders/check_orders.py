"""Replay three full two-doublet determinant orders with the repository checker."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "two-doublet-coverage"))
from replay import check_kernel


ORDERS = (
    ("1233333-200002022320101011100", 7651465747),
    ("1233333-200022023220001010101", 8772451004),
    ("1233333-200022023220001010101", 9309321916),
)


if __name__ == "__main__":
    for shape, word in ORDERS:
        check_kernel((shape, word, "S", 0))
        print(f"Excluded {shape} {word}", flush=True)
