"""Reconstruct the open orders for three-pair cells 721, 934 and 970."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'three-pair-order-extension'))
from partial_cover import run

if __name__ == '__main__':
    run(HERE, {721: (51495, 196), 934: (21859, 88), 970: (14651, 108)})
