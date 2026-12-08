"""Replay sparse linear implications and check that the subdivisions cover the root."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import re
import sys

from log_half_side import KNOTS, number, secant, tangent
from midpoint_replay import HERE, assertions
from linear_dual import proves
from star import frame
from z3replay import solve

sys.path.insert(0, str(HERE.parent / 'direction-area'))
from parallel_hull import check_constants, constraints


def parse(source):
    tokens = iter(re.findall(r'[^()\s]+|[()]', source))

    def expression(token):
        if token != '(':
            return token
        terms = []
        while (next_token := next(tokens)) != ')':
            terms.append(expression(next_token))
        return terms

    return expression(next(tokens))


def affine(term):
    if isinstance(term, str):
        if term.lstrip('-').isdigit():
            return {'': Fraction(term)}
        return {term: Fraction(1)}
    operator, *arguments = term
    terms = [affine(argument) for argument in arguments]
    if operator == '+':
        weights = [1] * len(terms)
    elif operator == '-':
        weights = [-1] if len(terms) == 1 else [1] + [-1] * (len(terms)-1)
    elif operator == '/' and len(terms) == 2 and set(terms[1]) == {''}:
        terms, weights = [terms[0]], [1 / terms[1]['']]
    elif operator == '*' and len(terms) == 2:
        factor, other = terms if set(terms[0]) == {''} else terms[::-1]
        if set(factor) != {''}:
            raise ValueError('Expected a rational scalar multiplier')
        terms, weights = [other], [factor['']]
    else:
        raise ValueError(f'Unexpected affine operator {operator}')
    result = Counter()
    for row, multiplier in zip(terms, weights):
        for key, value in row.items():
            result[key] += multiplier * value
    return dict(result)


def unpack(term):
    """Return closed upper inequalities. Relax every strict comparison outward."""
    operator, *args = term
    if operator == 'and' or (operator == 'or' and len(args) == 1):
        for part in args:
            yield from unpack(part)
    elif operator in ('<', '<=', '=', '>', '>='):
        signs = (1, -1) if operator == '=' else (1,) if operator in ('<', '<=') else (-1,)
        row = affine(['-', *args])
        for sign in signs:
            yield {key: sign * value for key, value in row.items() if value}
    else:
        raise ValueError(f'Unsupported fixed-layout constraint {operator}')


def tangent_row(i, point):
    m, c = tangent(point)
    return {f'Y{i}': -1, f'X{i}': m, '': c}


def chord_row(i, left, right):
    m, c = secant(left, right)
    return {f'Y{i}': 1, f'X{i}': -m, '': -c}


def bound_row(i, endpoint, upper):
    return {f'X{i}': 1 if upper else -1, '': -endpoint if upper else endpoint}


def base_rows(shape, word, layout):
    check_constants()
    rows = []
    source = assertions(shape, word, layout) + '\n' + constraints(shape, word)
    for line in source.splitlines():
        if line.startswith('(assert '):
            rows.extend(unpack(parse(line)[1]))
    _, orders = frame(shape, word)
    for idx, triple in enumerate(combinations(range(6), 3)):
        angles = []
        for i in triple:
            j, k = [v for v in triple if v != i]
            (lo, s), (hi, t) = sorted((orders[i][j], orders[i][k]))
            gap = f'(- z{i}_{hi} z{i}_{lo})'
            angles.append(gap if s == t else f'(- 180 {gap})')
        excess = f'X{4*idx}'
        rows.extend(unpack(parse(f'(= {excess} (/ (- (+ {" ".join(angles)}) 180) 2))')))
        for j in range(4):
            x, y = f'X{4*idx+j}', f'Y{4*idx+j}'
            if j:
                rows.extend(unpack(parse(f'(= {x} (- {angles[j-1]} {excess}))')))
            rows.extend(({x: -1}, {x: 1, '': -180}, {y: -1}))
        for j in range(3):
            k, l = [v for v in range(3) if v != j]
            identity = (f'(= side{triple[k]}_{triple[l]} (- (+ Y{4*idx} Y{4*idx+j+1}) '
                        f'Y{4*idx+k+1} Y{4*idx+l+1}))')
            rows.extend(unpack(parse(identity)))
    points = (Fraction(1,100), Fraction(1,10), Fraction(1,2), *map(Fraction,KNOTS),
              Fraction(359,2), Fraction(1799,10), Fraction(17999,100))
    for i in range(80):
        rows.extend(tangent_row(i, point) for point in points)
    return rows


def local_rows(intervals):
    rows = []
    for i, (left, right) in enumerate(intervals):
        if left:
            rows.append(bound_row(i, left, False))
        if right < 180:
            rows.append(bound_row(i, right, True))
        if left < right:
            for k in (1, 2, 3):
                rows.append(tangent_row(i, left + (right-left)*k/4))
            if 0 < left and right < 180:
                rows.append(chord_row(i, left, right))
    return rows


def smt_row(row):
    terms = []
    for key, value in row.items():
        if not value:
            continue
        if not key:
            terms.append(number(value))
        elif value == 1:
            terms.append(key)
        elif value == -1:
            terms.append(f'(- {key})')
        else:
            terms.append(f'(* {number(value)} {key})')
    return '0' if not terms else terms[0] if len(terms) == 1 else '(+ ' + ' '.join(terms) + ')'


def implication(rows, indices, target=None):
    if any(type(i) is not int or not 0 <= i < len(rows) for i in indices):
        raise ValueError('Invalid supporting-row index')
    active = [rows[i] for i in indices]
    if proves(active, target) or (target is not None and proves(active, None)):
        return
    names = set().union(*(row.keys() for row in active + [target or {}])) - {''}
    source = ['(set-logic QF_LRA)'] + [f'(declare-const {v} Real)' for v in sorted(names)]
    source.extend(f'(assert (<= {smt_row(row)} 0))' for row in active)
    if target is not None:
        source.append(f'(assert (> {smt_row(target)} 0))')
    if solve('\n'.join([*source, '(check-sat)'])) != 'unsat':
        raise ValueError('A supporting-row implication did not replay')


def decode_intervals(data):
    if len(data) != 80:
        raise ValueError('Expected four half-side variables in each of twenty triangles')
    intervals = []
    for pair in data:
        l, u = pair
        if type(l) is not int or type(u) is not int or not 0 <= l < u <= 1440:
            raise ValueError('Invalid eighth-degree enclosure')
        intervals.append((Fraction(l,8), Fraction(u,8)))
    return tuple(intervals)


def verify_bounds(rows, old, new, support):
    expected = [(i,k) for i, (first, second) in enumerate(zip(old,new))
                for k in (0,1) if first[k] != second[k]]
    if [(i,k) for i,k,_ in support] != expected:
        raise ValueError('Missing enclosure implication')
    for i, k, indices in support:
        implication(rows, indices, bound_row(i, new[i][k], k))


def verify(data):
    shape, word = data['shape'], data['word']
    cases = data.get('layouts', [data])
    layouts = [case['layout'] for case in cases]
    outside = assertions(shape, word, excluded_layouts=layouts)
    if solve('(set-logic QF_LRA)\n' + outside + '\n(check-sat)') != 'unsat':
        raise ValueError('A circular layout outside the archive survived')
    leaves = 0
    for case in cases:
        if case.get('shape', shape) != shape or case.get('word', word) != word:
            raise ValueError('Layout certificate belongs to a different determinant word')
        leaves += verify_fixed(dict(case, shape=shape, word=word))
    return leaves


def verify_fixed(data):
    """Check all branches after fixing the three singleton circular cuts."""
    shape, word, layout = data['shape'], data['word'], data['layout']
    rows = base_rows(shape, word, layout)
    intervals = ((Fraction(0),Fraction(180)),) * 80
    for item in data['initial_bounds']:
        new = decode_intervals(item['intervals'])
        verify_bounds(rows, intervals, new, item['proof'])
        rows.extend(local_rows(new))
        intervals = new
    pending = {(): (rows, intervals)}
    leaves = 0
    for node in data['tree']:
        path = tuple(tuple(step) for step in node['path'])
        if path not in pending:
            raise ValueError('Duplicate or unrequested subdivision')
        previous_rows, previous_intervals = pending.pop(path)
        current = decode_intervals(node['intervals'])
        verify_bounds(previous_rows, previous_intervals, current, node['enclosure_proof'])
        rows = previous_rows + local_rows(current)
        for i, tick in node['tangents']:
            if type(i) is not int or type(tick) is not int or not 0 <= i < 80 or not 0 < tick < 2880:
                raise ValueError('Invalid sixteenth-degree tangent')
            rows.append(tangent_row(i, Fraction(tick,16)))
        kind = node['kind']
        if kind == 'cut':
            implication(rows, node['contradiction'])
            leaves += 1
        elif kind == 'contract':
            pending[path + ((-1,0),)] = (rows,current)
        elif kind == 'split':
            i, tick = node['split']
            x = Fraction(tick,8)
            if not 0 <= i < 80 or not current[i][0] < x < current[i][1]:
                raise ValueError('Invalid subdivision')
            for side in (0,1):
                sub = list(current)
                l, u = current[i]
                sub[i] = (x,u) if side else (l,x)
                pending[path + ((i,tick,side),)] = (rows + [bound_row(i,x,not side)],tuple(sub))
        else:
            raise ValueError('Unknown node type')
    if pending or not leaves:
        raise ValueError('The subdivision does not cover its root')
    return leaves
