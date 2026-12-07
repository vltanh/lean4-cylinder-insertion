"""Placement of the bearing intervals of two disjoint monochromatic subsets."""
from itertools import combinations


def clauses(pivot, members, records, half):
    if len(records) < 4:
        return []
    rays = [r + (half if sign < 0 else 0) for r, sign, _, _ in records]
    period = 2*half
    # Every outward normal lies within 41 degrees of the same pivot bisector.
    starts = [a for a in rays if all((b-a) % period < half for b in rays)]
    if not starts:
        return ['(assert false)']
    origin = starts[0]
    order = [(r-origin) % period for r in rays]
    p, q = members
    twice = f'(* 4 (- a{p} a{q}))'
    # 467/4 <= min(|a_p-a_q|, 360-|a_p-a_q|).
    broad = (f'(or (and (>= {twice} 467) (<= {twice} 973))'
             f' (and (<= {twice} (- 467)) (>= {twice} (- 973))))')
    result = []

    def arc(i, j):
        r, s, _, _ = records[i]
        t, u, _, _ = records[j]
        lo, hi = sorted((r, t))
        gap = f'(- z{pivot}_{hi} z{pivot}_{lo})'
        return gap if s == u else f'(- 180 {gap})'

    for left_size, right_size in ((2, 2), (2, 3), (3, 3)):
        extent = {(2, 2): 0, (2, 3): 12, (3, 3): 170}[left_size, right_size]
        for a in combinations(range(len(records)), left_size):
            rest = [i for i in range(len(records)) if i not in a]
            for b in combinations(rest, right_size):
                if left_size == right_size and a > b:
                    continue
                lower_a, upper_a = min(a, key=order.__getitem__), max(a, key=order.__getitem__)
                lower_b, upper_b = min(b, key=order.__getitem__), max(b, key=order.__getitem__)
                same_a = '(= ' + ' '.join(records[i][3] for i in a) + ')'
                same_b = '(= ' + ' '.join(records[i][3] for i in b) + ')'
                condition = f'(and {same_a} {same_b})'
                cuts = []
                for last, first in ((upper_a, lower_b), (upper_b, lower_a)):
                    if order[last] <= order[first]:
                        cuts = ['false' if extent else broad]
                        break
                    if extent:
                        cuts.append(f'(>= (* 8 {arc(last, first)}) {extent})')
                if cuts:
                    conclusion = cuts[0] if len(cuts) == 1 else f'(and {" ".join(cuts)})'
                    result.append(f'(assert (=> {condition} {conclusion}))')
    return result

# Maximum pivot width in degrees, then the least reach to each side of the
# oriented pivot-foot difference, in eighths of a degree. None is vacuous.
BISECTOR_BOUNDS = (
    (105, 92, None), (110, 43, None), (115, 11, None), (120, -15, None),
    (125, -34, None), (130, -49, 245), (135, -61, 238), (140, -71, 236),
    (145, -77, 236), (150, -82, 233), (155, -85, 173), (160, -86, 137),
    (165, -86, 112), (170, -86, 96), (175, -86, 88), (180, -86, 85),
)


def bisector_clauses(pivot, members, records, half):
    if len(records) < 2:
        return []
    p, q = members
    difference = f'(- a{p} a{q})'
    twice_center = f'merCenter2_{pivot}'
    result = [f'(define-fun {twice_center} () Real '
              f'(+ a{p} a{q} (ite (> a{p} a{q}) 180 (- 180))))']
    bearings = []
    for index, (rank, sign, _, _) in enumerate(records):
        ray = rank + (half if sign < 0 else 0)
        raw, wrapped = f'merRaw2_{pivot}_{index}', f'merBearing2_{pivot}_{index}'
        result.append(f'(define-fun {raw} () Real (- (* 2 z{pivot}_{ray}) {twice_center}))')
        result.append(f'(define-fun {wrapped} () Real (ite (> {raw} 360) (- {raw} 720)'
                      f' (ite (< {raw} (- 360)) (+ {raw} 720) {raw})))')
        result.append(f'(assert (and (>= {wrapped} (- 82)) (<= {wrapped} 82)))')
        bearings.append(wrapped)

    for size in (2, 3):
        for chosen in combinations(range(len(records)), size):
            same = '(= ' + ' '.join(records[i][3] for i in chosen) + ')'
            previous = None
            for row in reversed(BISECTOR_BOUNDS):
                width, bound = row[0], row[size-1]
                if bound is None or bound == previous:
                    continue
                previous = bound
                condition = same
                if width < 180:
                    far = 360-width
                    narrow = (f'(or (and (>= {difference} (- {width})) (<= {difference} {width}))'
                              f' (>= {difference} {far}) (<= {difference} (- {far})))')
                    condition = f'(and {same} {narrow})'
                threshold = str(bound) if bound >= 0 else f'(- {-bound})'
                for direction in ('>=', '<='):
                    target = threshold if direction == '>=' else f'(- {threshold})'
                    test = ' '.join(f'({direction} (* 4 {bearings[i]}) {target})' for i in chosen)
                    result.append(f'(assert (=> {condition} (or {test})))')
    return result
