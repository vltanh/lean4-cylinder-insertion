"""Coarse angular inequalities using the catalogue cap table."""
from angular import WEIGHTS
from functools import cmp_to_key
from itertools import combinations
from star import frame, available


def formula(model, word, timeout=0, weights=WEIGHTS):
    """Construct the coarse finite disjunction for a restricted direction frame."""
    keys, orders = frame(model, word)
    n = len(model.split('-')[0])
    half_turn = n - 1
    ray_count = 2 * half_turn
    edges = tuple(combinations(range(n), 2))
    index = {p: i for i, p in enumerate(edges)}
    triples = sorted((sum((1 << j for j in t)) for t in combinations(range(n), 3)))
    triple_index = {k: j for j, k in enumerate(triples)}

    def chi(i, j, k):
        return (-1) ** ((word >> triple_index[1 << i | 1 << j | 1 << k] & 1) + (i > j) + (i > k) + (j > k))
    normal_rays = []
    positive_ray = []
    # Order signed cross-product rays around each directed axis.
    for i in range(n):
        J = [j for j in range(n) if j != i]
        f = J[0]

        def det(j, k):
            return (1 if i < j else -1) * (1 if i < k else -1) * chi(i, j, k)
        tags_or_signs = {j: 1 if j == f else det(f, j) for j in J}

        def cmp(j, k):
            return 0 if j == k else -tags_or_signs[j] * tags_or_signs[k] * det(j, k)
        L = [f] + sorted(J[1:], key=cmp_to_key(cmp))
        ns = [(index[tuple(sorted((i, j)))], tags_or_signs[j]) for j in L]
        ns += [(e, -o) for e, o in ns]
        normal_rays.append(ns)
        positive_ray.append({e: k for k, (e, o) in enumerate(ns) if o == 1})
    types, tags = model.split('-')
    types = list(map(int, types))
    tags_or_signs = list(map(int, tags))
    groups = []
    next_foot = 0
    clauses = [f'(set-option :timeout {timeout})', '(set-logic QF_LRA)']

    def var(t):
        clauses.append(f'(declare-fun {t} () Real)')
        return t

    def ass(e):
        clauses.append(f'(assert {e})')

    def num(x):
        return str(x) if x >= 0 else f'(- {-x})'
    azimuths = []
    heights = []
    foot_angles = []
    # Inside each radial sector, every folded angular height is affine.
    for i, t in enumerate(types):
        X = [var(f'z{i}_{k}') for k in range(ray_count + 1)]
        azimuths.append(X)
        ass(f'(= {X[0]} 0)')
        ass(f'(= {X[half_turn]} 180)')
        for k in range(half_turn):
            ass(f'(<= {X[k]} {X[k + 1]})')
        for k in range(half_turn + 1, ray_count + 1):
            ass(f'(= {X[k]} (+ {X[k - half_turn]} 180))')
        h = 1 if t == 3 else 2
        grp = []
        groups.append(grp)
        for j in range(h):
            v = next_foot
            next_foot += 1
            grp.append(v)
            a = var('a' + str(v))
            foot_angles.append(a)
            H = {e: var(f'h{v}_{e}') for e in positive_ray[i]}
            heights.append(H)
            for hh in H.values():
                ass(f'(and (<= (- 90) {hh}) (<= {hh} 90))')
            cases = []
            for k in available(keys[i])[len(grp) - 1]:
                cond = [f'(<= {X[k]} {a})', f'(<= {a} {X[k + 1]})']
                for e, b in positive_ray[i].items():
                    s = 1 if (k - b) % ray_count < half_turn else -1
                    c = 360 * int(k < b) if s == 1 else 360 * int(k >= b)
                    delta = f'(- {X[b]} {a})' if s == 1 else f'(- {a} {X[b]})'
                    cond += [f'(= {H[e]} (+ {num(90 - c)} {delta}))']
                cases.append('(and ' + ' '.join(cond) + ')')
            ass('(or ' + ' '.join(cases) + ')' if cases else 'false')
        if h == 2:
            a, b = [foot_angles[j] for j in grp]
            lo = (45, 99, 152)[t]
            hi = 360 - lo
            ass(f'(or (and (<= {lo} (- {a} {b}))(<= (- {a} {b}) {hi})) (and (<= {lo} (- {b} {a}))(<= (- {b} {a}) {hi})))')
    # The width of a retained pair bounds the sum of its angular heights.
    for i, group in enumerate(groups):
        if len(group) == 1:
            continue
        p, q = group
        bound = 180 - (45, 99, 152)[types[i]]
        for j in positive_ray[i]:
            f = 1 - 2 * (tags_or_signs[j] & 1)
            u, v = edges[j]
            tag = tags_or_signs[j] // 2
            ass(f'(and (<= {num(-bound)} (+ {heights[p][j]} {heights[q][j]}))(<= (+ {heights[p][j]} {heights[q][j]}) {bound}))')
            if tag == (1 if i == u else 2):
                outward = f if i == u else -f
                ass(f'(>= (* {num(outward)} (- {heights[p][j]} {heights[q][j]})) 99)')

    def ang(i, j, k):
        a = next((l for l, v in enumerate(normal_rays[i]) if v == (index[tuple(sorted((i, j)))], 1 if i < j else -1)))
        b = next((l for l, v in enumerate(normal_rays[i]) if v == (index[tuple(sorted((i, k)))], 1 if i < k else -1)))
        a, b = sorted((a, b))
        x = f'(- {azimuths[i][b]} {azimuths[i][a]})'
        return x if b - a <= half_turn else f'(- 360 {x})'
    for i, j, k in combinations(range(n), 3):
        a, b, c = (ang(i, j, k), ang(j, i, k), ang(k, i, j))
        ass(f'(>= (+ {a} {b} {c}) 180)')
        for u, v, w in [(a, b, c), (a, c, b), (b, c, a)]:
            ass(f'(<= (- (+ {u} {v}) {w}) 180)')
    # Apply the signed split and homogeneous cap bounds, then the certified
    # weighted clearance inequalities for each pair of feet.
    for e, (i, j) in enumerate(edges):
        r = tags_or_signs[e] // 2
        f = 1 - 2 * (tags_or_signs[e] & 1)
        for x, p in enumerate(groups[i]):
            for y, q in enumerate(groups[j]):
                s = f * (-1 if r == 1 and x or (r == 2 and y) else 1)
                if r:
                    outer = p if r == 1 else q
                    inner = q if r == 1 else p
                    outward = s if r == 1 else -s
                    ass(f'(>= (* {num(outward)} {heights[outer][e]}) 31)')
                    ass(f'(and (<= (- 14) {heights[inner][e]})(<= {heights[inner][e]} 14))')
                else:
                    for v, tag, ds in ((p, types[j], s), (q, types[i], -s)):
                        lower = 90 - (100, 84, 59, 104)[tag]
                        ass(f'(>= (* {num(ds)} {heights[v][e]}) {num(lower)})')
                for k, l, M in weights:
                    ass(f'(>= (- (* {num(s * k)} {heights[p][e]}) (* {num(s * l)} {heights[q][e]})) {num(90 * (k + l) - M)})')
    return '\n'.join(clauses + ['(check-sat)'])
