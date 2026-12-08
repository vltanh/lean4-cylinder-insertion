"""Shared log tangents of spherical half-sides from the four half-excesses."""
from itertools import combinations

from sine_metric import knots
from star import frame


def constraints(shape, word, shared_sines=False):
    n = len(shape.split('-')[0])
    _, orders = frame(shape, word)
    clauses = []

    def tangent(edge):
        return 'hsK' + '_'.join(map(str, edge))

    for edge in combinations(range(n), 2):
        value = tangent(edge)
        clauses.append(f'(declare-const {value} Real)')
        if shared_sines:
            side_log = 'mL' + '_'.join(map(str, edge))
            clauses.append(f'(assert (<= (- {value} 16) {side_log}))')
            clauses.append(f'(assert (<= (- (- {value}) 16) {side_log}))')
            clauses.append(f'(assert (or (<= {side_log} {value}) (<= {side_log} (- {value}))))')

    cutoffs = knots((1, 3, 5, 9, 15, 23, 32, 43, 55, 67, 79, 87))
    for triple in combinations(range(n), 3):
        tag = '_'.join(map(str, triple))
        angles = []
        for i in triple:
            a, b = [j for j in triple if j != i]
            first, sign_a = orders[i][a]
            last, sign_b = orders[i][b]
            lo, hi = sorted((first, last))
            folded = f'(- z{i}_{hi} z{i}_{lo})'
            angles.append(folded if sign_a == sign_b else f'(- 180 {folded})')
        total = '(+ ' + ' '.join(angles) + ')'
        twice = [f'(- {total} 180)']
        twice.extend(f'(- (+ 180 (* 2 {angle})) {total})' for angle in angles)
        logs = []
        for i, expression in enumerate(twice):
            minus_log = f'hq{tag}_{i}'
            angle = f'he{tag}_{i}'
            clauses.extend((f'(declare-const {minus_log} Real)', f'(declare-const {angle} Real)',
                            f'(assert (= {angle} {expression}))', f'(assert (> {angle} 0))',
                            f'(assert (>= {minus_log} 0))'))
            logs.append(minus_log)
            for cutoff, lower, upper in cutoffs:
                lo, hi = 2*cutoff, 360-2*cutoff
                inside = f'(and (>= {angle} {lo}) (<= {angle} {hi}))'
                clauses.append(f'(assert (=> {inside} (<= {minus_log} {upper})))')
                if lower:
                    outside = f'(or (<= {angle} {lo}) (>= {angle} {hi}))'
                    clauses.append(f'(assert (=> {outside} (>= {minus_log} {lower})))')
        for i in range(3):
            a, b = [j for j in range(3) if j != i]
            value = tangent((triple[a], triple[b]))
            difference = f'(- (+ {logs[0]} {logs[i+1]}) {logs[a+1]} {logs[b+1]})'
            clauses.append(f'(assert (= (* 2 {value}) {difference}))')
    return '\n'.join(clauses)
