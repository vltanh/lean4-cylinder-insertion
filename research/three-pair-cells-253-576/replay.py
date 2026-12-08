"""Reconstruct the open orders for three-pair cells 253 and 576."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'three-pair-order-extension'))
from partial_cover import run

if __name__ == '__main__':
    run(HERE, {253: (34097, 9), 576: (32103, 9)})
