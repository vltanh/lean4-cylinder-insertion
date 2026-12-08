"""Reconstruct the open orders for three-pair cells 401, 1016."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'three-pair-order-extension'))
from partial_cover import run

if __name__ == '__main__':
    run(HERE, {401: (18994, 11), 1016: (40258, 11)})
