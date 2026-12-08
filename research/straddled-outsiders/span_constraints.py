"""Bearing-span inequalities for straddled outsiders on one meridional branch."""
from itertools import combinations


# Upper pivot width in degrees, then lower spans for two and three outsiders
# in eighths of a degree. A zero omits that entry.
SPAN_BOUNDS = (
    (110, 207, 0), (120, 186, 0), (130, 169, 501), (140, 154, 501),
    (150, 144, 501), (155, 141, 461), (160, 140, 414),
    (165, 140, 382), (170, 140, 361), (175, 140, 349), (180, 140, 345),
)


def clauses(pivot, members, records):
    result = []
    p, q = members
    difference = f'(- a{p} a{q})'
    for size in (2, 3):
        for subset in combinations(records, size):
            same = '(= ' + ' '.join(record[3] for record in subset) + ')'
            gaps = []
            for (r, s, _, _), (t, u, _, _) in combinations(subset, 2):
                lo, hi = sorted((r, t))
                gap = f'(- z{pivot}_{hi} z{pivot}_{lo})'
                if s != u:
                    gap = f'(- 180 {gap})'
                gaps.append(gap)
            previous = None
            for row in reversed(SPAN_BOUNDS):
                width, span = row[0], row[size-1]
                if not span or span == previous:
                    continue
                previous = span
                condition = same
                if width < 180:
                    far = 360 - width
                    narrow = (f'(or (and (>= {difference} (- {width})) (<= {difference} {width}))'
                              f' (>= {difference} {far}) (<= {difference} (- {far})))')
                    condition = f'(and {same} {narrow})'
                tests = [f'(>= (* 8 {gap}) {span})' for gap in gaps]
                extent = tests[0] if size == 2 else '(or ' + ' '.join(tests) + ')'
                result.append(f'(assert (=> {condition} {extent}))')
    return result
