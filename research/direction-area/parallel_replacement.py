"""Necessary parallel replacement tests for an axis and six or more outsiders."""
from itertools import combinations

from parallel_bisectors import block_count, feet_by_group, number, scalar, separating_thresholds
from star import frame


def constraints(shape, word):
    types, codes = shape.split('-')
    _, orders = frame(shape, word)
    groups = feet_by_group(types)
    total = sum(map(len, groups))
    edges = list(combinations(range(len(types)), 2))
    lines = []
    for i, group in enumerate(groups):
        outside_count = total-len(group)
        if outside_count < 6:
            continue
        for endpoint, pivot in enumerate(group):
            blockers = {}
            for edge, (first, second) in enumerate(edges):
                if i not in (first, second):
                    continue
                other = first if i == second else second
                ray, orientation = orders[i][other]
                orientation *= 1 if i < other else -1
                for step in (1, -1, 2, -2):
                    angle = 45*step % 360
                    raw = scalar(lines, f'rR{pivot}_{edge}_{angle}', f'(+ (- a{pivot} z{i}_{ray}) {angle})')
                    offset = scalar(lines, f'rO{pivot}_{edge}_{angle}', f'(ite (> {raw} 360) (- {raw} 360) {raw})')
                    folded = f'(ite (<= {offset} 0) (+ 90 {offset}) (ite (<= {offset} 180) (- 90 {offset}) (- {offset} 270)))'
                    height = scalar(lines, f'rH{pivot}_{edge}_{angle}', folded)
                    if orientation < 0:
                        height = f'(- {height})'
                    for index, outsider in enumerate(groups[other]):
                        outer, reverse = divmod(int(codes[edge]), 2)
                        left, right = (endpoint, index) if i < other else (index, endpoint)
                        negative = reverse ^ (outer == 1 and left == 1) ^ (outer == 2 and right == 1) ^ (i > other)
                        signed_test = '>=' if negative else '<='
                        name = f'rB{pivot}_{outsider}_{angle}'
                        blockers[step, outsider] = name
                        lines.append(f'(declare-const {name} Bool)')
                        lines.append(f'(assert (=> {name} ({signed_test} {height} h{pivot}_{edge})))')
                        for a, b in separating_thresholds():
                            outside_height = f'h{outsider}_{edge}'
                            for x, y in ((height, outside_height), (outside_height, height)):
                                lines.append(f'(assert (=> {name} (or (< {x} {number(a)}) (> {y} {number(b)}))))')
            for k, l in ((1, 2), (-1, -2), (-1, 1)):
                union = [f'(or {blockers[k,q]} {blockers[l,q]})'
                         for j, others in enumerate(groups) if i != j for q in others]
                lines.append(f'(assert (>= {block_count(union)} {outside_count-5}))')
    return '\n'.join(lines)
