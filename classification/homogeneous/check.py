"""Validate the exact Farkas covering of the local angular cut choices."""
import argparse, gzip, itertools, json
from pathlib import Path
from math import prod
import numpy as np
from angle_system import build


def verify(line, path):
    rows, low, high, groups = build(line)
    with gzip.open(path, 'rt') as handle:
        certificate = json.load(handle)
    # Each row disables a family of assignments. All fixed and residual products
    # use unbounded Python integers. The bounded batch enumeration below checks
    # that summing even worst-case extrema fits signed 64-bit arithmetic.
    discrete = {v for group in groups for v in group}
    n = len(low)
    assignments = list(itertools.product(*groups))
    possibilities = np.array(assignments,dtype=np.int32).reshape(len(assignments),len(groups))
    for multipliers in certificate:
        residue = [0]*n
        rhs = 0
        seen = set()
        for index, value in multipliers:
            assert type(index) is int and 0<=index<len(rows) and index not in seen
            assert type(value) is int and value>0
            seen.add(index)
            entries, bound = rows[index]
            rhs += value*bound
            for j, coeff in entries.items():
                residue[j] += value*coeff
        deficit = sum(min(low[j]*v, high[j]*v) for j,v in enumerate(residue) if j not in discrete)-rhs
        lbound = deficit+sum(min(residue[j] for j in group) for group in groups)
        ubound = deficit+sum(max(residue[j] for j in group) for group in groups)
        assert abs(deficit)+sum(max(abs(residue[j]) for j in group) for group in groups)<2**63
        assert max(map(abs,residue), default=0)<2**63
        if lbound>0:
            possibilities = possibilities[:0]
        elif ubound>0:
            row = np.asarray(residue,dtype=np.int64)
            keep = deficit + row[possibilities].sum(axis=1) <= 0
            possibilities = possibilities[keep]
    assert len(possibilities)==0,(path,len(possibilities))
    return len(certificate), prod(len(group) for group in groups)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('orders',type=Path)
    parser.add_argument('certificates',type=Path)
    parser.add_argument('--all-nonconvex',action='store_true')
    args=parser.parse_args(); data=args.orders.read_text().splitlines()
    files=sorted(args.certificates.glob('*.json.gz'),key=lambda p:int(p.name.split('.')[0]))
    nodes=assignments=0; indices=set()
    for f in files:
        index=int(f.name.split('.')[0]);assert 0<=index<len(data) and index not in indices
        indices.add(index);c,a=verify(data[index],f);nodes+=c;assignments+=a
    if args.all_nonconvex:
        n={35:7,56:8,84:9}[len(data[0].split()[1])]
        assert indices=={i for i,row in enumerate(data) if int(row.split()[0])<n}
    print(f'{len(indices)} order types, {nodes} exact nonnegative Farkas combinations, {assignments} assignments covered.')
