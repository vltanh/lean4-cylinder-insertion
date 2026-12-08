"""Enumerate Eulerian sign graphs compatible with several narrow doublets."""
import argparse
from collections import Counter
import csv
import io
from fractions import Fraction
from functools import cache
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]

def adjacency(graph):
    neighbors = [0]*9
    for j in range(9):
        for i in range(j):
            if graph >> (j*(j-1)//2+i) & 1:
                neighbors[i] |= 1 << j
                neighbors[j] |= 1 << i
    assert all(n.bit_count()%2==0 for n in neighbors)
    return neighbors


def maximum_narrow_pairs(graph):
    neighbors = adjacency(graph)
    twins = [[0]*9 for _ in range(2)]
    for i,j in combinations(range(9),2):
        if not ((neighbors[i]^neighbors[j]) & ~(1<<i | 1<<j)):
            sign = (neighbors[i] >> j) & 1
            twins[sign][i] |= 1 << j
            twins[sign][j] |= 1 << i

    @cache
    def matching(left,sign):
        if not left:
            return 0
        bit = left & -left
        i = bit.bit_length()-1
        left ^= bit
        best = matching(left,sign)
        choices = left & twins[sign][i]
        while choices:
            bit = choices & -choices
            choices ^= bit
            best = max(best,1+matching(left^bit,sign))
        return best
    return max(matching((1<<9)-1,sign) for sign in range(2))


def row_distances(graph):
    neighbors = adjacency(graph)
    distances = []
    for i, j in combinations(range(9), 2):
        mismatches = (neighbors[i] ^ neighbors[j]) & ~((1 << i) | (1 << j))
        count = mismatches.bit_count()
        distances.append(min(count, 7-count))
    return distances


def check_row_distances(masks):
    assert Fraction(64, 81) * Fraction(5, 4) < 1
    assert Fraction(8, 9) - Fraction(1, 5) == Fraction(31, 45)
    assert Fraction(1, 25) / (Fraction(8, 9) * Fraction(31, 45)) < Fraction(13, 50)**2
    assert (2 - Fraction(19, 25)**2)**2 > 2
    distances = [row_distances(graph) for graph in masks]
    all_pairs = Counter(count for distances_in_label in distances for count in distances_in_label)
    per_label = Counter(min(distances_in_label) for distances_in_label in distances)
    assert all_pairs == {0: 1694, 1: 4420, 2: 12190, 3: 18560}
    assert per_label == {0: 670, 1: 323, 2: 30, 3: 1}
    for minimum in range(4):
        print(f'Minimum {minimum}: {per_label[minimum]} labels, '
              f'{all_pairs[minimum]} individual pairs with row distance {minimum}.')
    print('Labels with minimum at least two:',
          ' '.join(str(label) for label, row in enumerate(distances) if min(row) >= 2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--csv',action='store_true',help='emit the bound for each sign label')
    p.add_argument('--open',action='store_true',help='apply the filter to open three-doublet labels')
    p.add_argument('--row-distance', action='store_true', help='replay the signed direction-cap census')
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        exe=Path(temp)/'representatives'
        subprocess.run(['c++','-std=c++17','-O3',str(ROOT/'checkpoint/enumerate_chiralities.cpp'),
                        '-o',str(exe)],check=True)
        text=subprocess.check_output([exe,'--up-to-reflection'],text=True)
    masks=list(map(int,text.splitlines()))
    assert len(masks)==1024 and masks==sorted(set(masks))
    if args.row_distance:
        check_row_distances(masks)
        return
    caps=[maximum_narrow_pairs(g) for g in masks]
    if args.csv:
        out=csv.writer(sys.stdout)
        out.writerow(['sign_class_id','eulerian_mask','max_disjoint_twin_pairs'])
        out.writerows((i,g,caps[i]) for i,g in enumerate(masks))
    elif args.open:
        ledger=subprocess.check_output([sys.executable,str(ROOT/'checkpoint/live_ledger.py'),'--csv'],text=True)
        labels=[int(row['sign_class_id']) for row in csv.DictReader(io.StringIO(ledger))
                if row['status']=='open' and row['parallel_multiplicities']=='2+2+2+1+1+1']
        print('Open three-doublet labels:',len(labels))
        for k in (1,2,3):
            print('At least',k,'narrow doublets possible by this test:',sum(caps[i]>=k for i in labels))
    else:
        print('Maximum disjoint twin pairs of the same internal sign:',sorted(Counter(caps).items()))
        assert Counter(caps)=={0:354,1:412,2:195,3:52,4:11}

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
