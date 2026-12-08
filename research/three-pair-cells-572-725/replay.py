"""Reconstruct the open orders for three-pair cells 572 and 725."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'three-pair-order-extension'))
from partial_cover import run

if __name__ == '__main__':
    run(HERE, {572: (44718, 12), 725: (15086, 12)})
