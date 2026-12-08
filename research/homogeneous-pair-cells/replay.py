"""Replay midpoint certificates for complete six-direction homogeneous assignments."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from midpoint_replay import formula
from z3replay import solve


@cache
def index():
    entries = json.loads((HERE / 'words.json').read_text())
    table = {(shape, word): method for shape, word, method in entries}
    if len(table) != len(entries):
        raise ValueError('Repeated determinant word')
    return table


def verify_word(shape, word):
    method = index()[shape, word]
    kinds, codes = shape.split('-')
    if (len(kinds) != 6 or kinds.count('0') != 3 or kinds.count('3') != 3
            or len(codes) != 15 or set(codes) - set('01')):
        raise ValueError('Expected three normalized homogeneous pairs and three singletons')
    if method == 'midpoint':
        if solve(formula(shape,word)) != 'unsat':
            raise ValueError(f'Midpoint inequalities are feasible for {shape} {word}')
    elif method == 'branch':
        from branch_replay import verify
        path = HERE / f'branch-{shape}-{word}.json.gz'
        if not path.exists():
            path = HERE / f'branch-{word}.json.gz'
        with gzip.open(path, 'rt') as stream:
            data = json.load(stream)
        if (data['shape'], data['word']) != (shape,word):
            raise ValueError('Subdivision belongs to a different determinant word')
        verify(data)
    else:
        raise ValueError(f'Unknown midpoint method {method}')


def verify_pair(key):
    verify_word(*key)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--shape')
    parser.add_argument('--word', type=int)
    args = parser.parse_args()
    keys = [key for key in index() if (args.shape is None or args.shape == key[0])
            and (args.word is None or args.word == key[1])]
    if not keys:
        raise SystemExit('No matching certificate')
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(verify_pair, keys))
    print(f'Verified {len(keys)} homogeneous direction words')
