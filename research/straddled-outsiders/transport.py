"""Meridional transport bounds for outsiders straddled by one parallel pair."""
from itertools import combinations
from star import frame


def constraints(shape, word, with_span=False, with_blocks=False, with_bisector=False):
    kinds, tags = shape.split('-')
    _, orders = frame(shape, word)
    groups = []
    first = 0
    for kind in kinds:
        size = 1 if kind == '3' else 2
        groups.append(range(first, first + size))
        first += size
    pairs = {p: k for k, p in enumerate(combinations(range(len(kinds)), 2))}
    half = len(kinds) - 1
    clauses = []
    for pivot, members in enumerate(groups):
        if len(members) != 2:
            continue
        records = []
        for j, feet in enumerate(groups):
            if j == pivot:
                continue
            edge = pairs[tuple(sorted((pivot, j)))]
            role, bit = divmod(int(tags[edge]), 2)
            if role != (1 if pivot < j else 2):
                continue
            index_sign = 1 if pivot < j else -1
            outward = (1 - 2*bit)*index_sign
            rank, sign = orders[pivot][j]
            # The original increasing-order common normal, then the outward choice.
            pivot_sign = sign*index_sign*outward
            other_rank, other_sign = orders[j][pivot]
            increasing = other_sign*(-index_sign)
            normal = f'z{j}_{other_rank + half*(increasing < 0)}'
            for foot in feet:
                a = f'a{foot}'
                # Positive sine of the azimuth relative to the increasing-order normal.
                sine_positive = f'(or (and (> {a} {normal}) (< {a} (+ {normal} 180))) (< {a} (- {normal} 180)))'
                # A global minus in all branch names leaves their equality unchanged.
                branch = f'merBranch{pivot}_{foot}'
                expr = sine_positive if index_sign > 0 else f'(not {sine_positive})'
                clauses.append(f'(define-fun {branch} () Bool {expr})')
                height = f'h{foot}_{edge}'
                phase = height if outward > 0 else f'(- {height})'
                records.append((rank, pivot_sign, phase, branch))
        if len(records) > 6:
            return '(assert false)'
        for (r, s, x, b), (t, u, y, c) in combinations(records, 2):
            lo, hi = sorted((r, t))
            delta = f'(- z{pivot}_{hi} z{pivot}_{lo})'
            if s != u:
                delta = f'(- 180 {delta})'
            # The two alternatives express delta + abs(x-y) > 44.98 degrees.
            bound = f'(- (/ 2249 50) {delta})'
            gap = f'(or (> (- {x} {y}) {bound}) (> (- {y} {x}) {bound}))'
            clauses.append(f'(assert (=> (= {b} {c}) {gap}))')
        for four in combinations(records, 4):
            branches = ' '.join(row[3] for row in four)
            clauses.append(f'(assert (not (= {branches})))')
        if with_span:
            from span_constraints import clauses as span_clauses
            clauses.extend(span_clauses(pivot, members, records))
        if with_blocks:
            from block_constraints import clauses as block_clauses
            clauses.extend(block_clauses(pivot, members, records, half))
        if with_bisector:
            from block_constraints import bisector_clauses
            clauses.extend(bisector_clauses(pivot, members, records, half))
    return '\n'.join(clauses)


def width_constraints(shape):
    """Use the width needed for two or three outsiders on the same branch.

    Add these cuts after constraints(shape, word), which defines the branch signs.
    """
    kinds, tags = shape.split('-')
    groups = []
    first = 0
    for kind in kinds:
        count = 1 if kind == '3' else 2
        groups.append(range(first, first + count))
        first += count
    edges = list(combinations(range(len(groups)), 2))
    clauses = []
    for pivot, group in enumerate(groups):
        if len(group) != 2:
            continue
        branches = []
        for tag, (i, j) in zip(map(int, tags), edges):
            if pivot == i and tag // 2 == 1:
                other = j
            elif pivot == j and tag // 2 == 2:
                other = i
            else:
                continue
            branches.extend(f'merBranch{pivot}_{foot}' for foot in groups[other])
        if len(branches) > 6:
            return '(assert false)'
        p, q = group
        delta = f'(* 2 (- a{p} a{q}))'
        for count, twice_width in [(2, 207), (3, 253)]:
            if len(branches) < count:
                continue
            high = 720 - twice_width
            cut = (f'(or (and (>= {delta} {twice_width}) (<= {delta} {high}))'
                   f' (and (<= {delta} (- {twice_width})) (>= {delta} (- {high}))))')
            if len(branches) >= 2*count - 1:
                clauses.append(f'(assert {cut})')
            else:
                for subset in combinations(branches, count):
                    clauses.append(f'(assert (=> (= {" ".join(subset)}) {cut}))')
    return '\n'.join(clauses)
