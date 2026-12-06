"""Check the five-singleton obstruction with integer Farkas combinations."""

from collections import defaultdict
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path
import re
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ANGULAR = HERE.parent / 'three-doublets'
SHAPE, WORD = '33333-0000001101', 48
SELECTED_FEET = (0, 3, 4)
CONSTANT = '#'


def expression(line):
    """Read one assertion from the angular generator's S-expression output."""
    tokens = iter(re.findall(r'\(|\)|[^\s()]+', line))

    def read(token):
        if token != '(':
            return token
        items = []
        for token in tokens:
            if token == ')':
                return items
            items.append(read(token))
        raise ValueError('Incomplete angular expression')

    result = read(next(tokens))
    if next(tokens, None) is not None or len(result) != 2 or result[0] != 'assert':
        raise ValueError('Expected one assertion')
    return result[1]


def affine(node):
    if isinstance(node, str):
        return {CONSTANT: int(node)} if re.fullmatch(r'-?\d+', node) else {node: 1}
    op, *args = node
    if op == '*' and len(args) == 2:
        scalar, vector = map(affine, args)
        if set(scalar) != {CONSTANT}:
            raise ValueError('Nonconstant multiplier')
        return {name: scalar[CONSTANT] * v for name, v in vector.items()}
    if op not in ('+', '-') or not args:
        raise ValueError(f'Unsupported affine expression {node}')
    result = defaultdict(int)
    for j, value in enumerate(args):
        sign = -1 if op == '-' and (len(args) == 1 or j) else 1
        for name, v in affine(value).items():
            result[name] += sign * v
    return result


def normalise(coefficients, sign=1):
    divisor = gcd(*coefficients.values())
    return tuple(sorted((name, sign*v//divisor) for name, v in coefficients.items() if v))


def inequalities(node):
    op, *args = node
    if op == 'and':
        return set().union(*(inequalities(arg) for arg in args))
    if op not in ('<=', '>=', '=') or len(args) != 2:
        raise ValueError(f'Expected a linear comparison, got {op}')
    row = affine(['-', *args])
    if not any(row.values()):
        return set()
    signs = (1, -1) if op == '=' else (1,) if op == '<=' else (-1,)
    return {normalise(row, sign) for sign in signs}


def distance_rows(orders):
    """Apply |h(n)-h(m)| <= angle(n,m) also with m replaced by -m."""
    edges = list(combinations(range(5), 2))
    rows = set()
    for i, order in enumerate(orders):
        def height(j):
            e = edges.index(tuple(sorted((i, j))))
            flip = order[j][1] * (1 if i < j else -1)
            return f'h{i}_{e}', flip

        for j, k in combinations(order, 2):
            low, high = sorted((order[j][0], order[k][0]))
            lo, hi = f'z{i}_{low}', f'z{i}_{high}'
            h, sign_h = height(j)
            g, sign_g = height(k)
            for sign in (1, -1):
                rows.add(normalise({h: sign*sign_h, g: -sign*sign_g, lo: 1, hi: -1}))
                rows.add(normalise({h: sign*sign_h, g: sign*sign_g, lo: -1, hi: 1,
                                    CONSTANT: -180}))
    return rows


def sector_rows():
    from enhanced import formula
    from star import frame

    _, orders = frame(SHAPE, WORD)
    common = distance_rows(orders)
    sectors = {}
    foot_clause = re.compile(r'^\(assert \(or \(and \(<= z\d+_\d+ a(\d+)\)')
    for line in formula(SHAPE, WORD).splitlines():
        if not line.startswith('(assert '):
            continue
        node = expression(line)
        if node[0] != 'or':
            common.update(inequalities(node))
            continue
        foot = foot_clause.match(line)
        if foot and int(foot[1]) in SELECTED_FEET:
            i = int(foot[1])
            if i in sectors:
                raise ValueError(f'Duplicate sector disjunction for foot {i}')
            sectors[i] = [inequalities(branch) for branch in node[1:]]
    if set(sectors) != set(SELECTED_FEET) or any(len(s) != 8 for s in sectors.values()):
        raise ValueError('Expected eight sectors for each of the three retained feet')
    rows = sorted(common.union(*(branch for options in sectors.values() for branch in options)))
    index = {row: i for i, row in enumerate(rows)}
    common_ids = {index[row] for row in common}
    choices = [[{index[row] for row in branch} for branch in sectors[i]] for i in SELECTED_FEET]
    return rows, common_ids, choices


def verify():
    if str(ANGULAR) not in sys.path:
        sys.path.insert(0, str(ANGULAR))
    rows, common, choices = sector_rows()
    archive = json.loads((HERE / 'five_singletons.json').read_text())
    supports = []
    for certificate in archive:
        total = defaultdict(int)
        support = set()
        for i, weight in certificate:
            if type(i) != int or not 0 <= i < len(rows) or type(weight) != int or weight <= 0:
                raise ValueError('Invalid Farkas row or multiplier')
            support.add(i)
            for name, coefficient in rows[i]:
                total[name] += weight * coefficient
        if total.pop(CONSTANT, 0) <= 0 or any(total.values()):
            raise ValueError('The weighted sum gives no contradiction')
        supports.append(support - common)
    count = 0
    for branches in product(*choices):
        available = set.union(*branches)
        if not any(support <= available for support in supports):
            raise ValueError(f'Uncovered sector product {count}')
        count += 1
    return len(archive), count


if __name__ == '__main__':
    # The combined replay verifies this same table in the projection stage.
    with TemporaryDirectory() as directory:
        generator = Path(directory) / 'fine_table.py'
        copyfile(ANGULAR / generator.name, generator)
        subprocess.run([sys.executable, generator], check=True, stdout=subprocess.DEVNULL)
        if json.loads(generator.with_name('fine_weights.json').read_text()) != json.loads(
                (ANGULAR / 'fine_weights.json').read_text()):
            raise ValueError('Facing-angle weights disagree with their rational bounds')
    proofs, products = verify()
    print(f'Verified {proofs} integer Farkas sums covering {products} sector products.')
