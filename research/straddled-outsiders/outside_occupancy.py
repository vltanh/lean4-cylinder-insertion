"""Sign-specific exterior group sizes and normal bearings at a wide parallel pair."""
from fractions import Fraction
from functools import cache
from itertools import combinations


@cache
def check_constant():
    from split_graph import sb

    assert sb(Fraction(68, 5))[0] > 1 - Fraction(7653, 10000)


# Count, positive/negative exterior sign, low width, high width.  The widths
# are twice h, with effective sign-group widths of 180-h and h respectively.
CAPACITIES = (
    (6, False, '152', '180'),
    (5, False, '(/ 645 4)', '180'),
    (4, False, '(/ 1385 8)', '180'),
    (3, True, '152', '(/ 1385 8)'),
    (2, True, '152', '(/ 645 4)'),
    (4, True, '152', '180'),
)


def constraints(shape, word, with_fans=True, with_incoming=True):
    from star import frame

    check_constant()
    kinds, codes = shape.split('-')
    edges = list(combinations(range(len(kinds)), 2))
    _, orders = frame(shape, word)
    groups = []
    first = 0
    for kind in kinds:
        end = first + 1 + (kind != '3')
        groups.append(range(first, end))
        first = end
    clauses = []
    for pivot, members in enumerate(groups):
        if len(members) != 2:
            continue
        p, q = members
        width = f'ow{pivot}'
        delta = f'(- a{p} a{q})'
        magnitude = f'(ite (>= {delta} 0) {delta} (- {delta}))'
        clauses.append(f'(define-fun {width} () Real '
                       f'(ite (<= {magnitude} 180) {magnitude} (- 360 {magnitude})))')
        outside = []
        incoming = 0
        for edge, ((i, j), code) in enumerate(zip(edges, map(int, codes))):
            if pivot != i and pivot != j:
                continue
            role, bit = divmod(code, 2)
            if role == (1 if pivot == i else 2):
                continue
            other = j if pivot == i else i
            incoming += int(role != 0)
            # A positive sign means the outside foot lies above both pivot feet
            # along the raw increasing-label normal. The sum fixes its orientation.
            sign = (1 if pivot == j else -1) * (1-2*bit)
            height_sum = f'(+ h{p}_{edge} h{q}_{edge})'
            for endpoint, foot in enumerate(groups[other]):
                foot_sign = -sign if endpoint and role else sign
                flag = f'of{pivot}_{foot}'
                op = '>' if foot_sign > 0 else '<'
                clauses.append(f'(define-fun {flag} () Bool ({op} {height_sum} 0))')
                outside.append((other, flag))
        for count, positive, low, high in CAPACITIES:
            for subset in combinations(outside, count):
                signs = [flag if positive else f'(not {flag})' for _, flag in subset]
                clauses.append(f'(assert (not (and (>= {width} {low}) (<= {width} {high}) '
                               f'(< {width} 180) {" ".join(signs)})))')
        if len(outside) > 6:
            clauses.append(f'(assert (< {width} 152))')
        if with_fans:
            for (left, front_left), (right, front_right) in combinations(outside, 2):
                if left == right:
                    continue
                a, b = sorted((orders[pivot][left][0], orders[pivot][right][0]))
                raw = f'(- z{pivot}_{b} z{pivot}_{a})'
                gap = f'(ite (<= {raw} 90) {raw} (- 180 {raw}))'
                # For the normalized bearings the two bounds on |alpha| are
                # width/2-76.4 (positive) and 103.6-width/2 (negative).
                clauses.append(f'(assert (=> (>= {width} 152) (< {gap} (- (/ 1036 5) {width}))))')
                interior = f'(and (>= {width} 152) (< {width} 180)'
                clauses.append(f'(assert (=> {interior} (or {front_left} {front_right})) '
                               f'(< {gap} (/ 136 5))))')
                clauses.append(f'(assert (=> {interior} {front_left} {front_right}) '
                               f'(< {gap} (- {width} (/ 764 5)))))')
        if with_incoming and incoming >= 2:
            # Each incoming doublet supplies one outsider of each sign, and a
            # straddled pivot has width >152 degrees. At 180 both bounds hold.
            if incoming >= 4:
                clauses.append('(assert false)')
            else:
                cutoff = '(/ 645 4)' if incoming == 2 else '(/ 1385 8)'
                clauses.append(f'(assert (> {width} {cutoff}))')
    return '\n'.join(clauses)
