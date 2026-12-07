"""Regenerate the listed two-doublet labels and verify every geometric restriction."""
import argparse
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, default=HERE.parents[1])
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    root = args.repository.resolve()
    sys.path.insert(0, str(root/'research/additional-doublet-cells'))
    from replay import check
    check(root, args.workers, HERE/'certificates.json')
