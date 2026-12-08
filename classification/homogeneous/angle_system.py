"""Build exact integer angular inequalities from one planar orientation table."""
from functools import cmp_to_key
from itertools import combinations
from facets import facets


def add_maps(*weighted_maps):
    result = {}
    for weight, entries in weighted_maps:
        for index, coefficient in entries.items():
            result[index] = result.get(index, 0) + weight*coefficient
    return {index: coefficient for index, coefficient in result.items() if coefficient}


def build(line):
    hull_size, signs = line.split()
    n = {35: 7, 56: 8, 84: 9}[len(signs)]
    assert set(signs) <= {'0', '1'}
    orient = {}
    for (i, j, k), bit in zip(combinations(range(n), 3), signs):
        sign = 2*int(bit)-1
        for a, b, c in [(i,j,k), (j,k,i), (k,i,j)]:
            orient[a,b,c], orient[a,c,b] = sign, -sign
    support = {i: [j for j in range(n) if j != i and
                   all(orient[i,j,k] > 0 for k in range(n) if k not in (i,j))]
               for i in range(n)}
    hull = {i for i in range(n) if support[i]}
    assert len(hull) == int(hull_size)
    directed = n*(n-1)
    gap = lambda i,j: i*(n-1)+j-int(j>i)
    bearing = lambda i,j: directed+gap(i,j)
    cut = lambda i,j: 2*directed+gap(i,j)
    moment = lambda i: 3*directed+i
    low = [0]*(3*directed)+[-104]*n
    high = [180]*directed+[104]*directed+[1]*directed+[720]*n
    groups, lower_rows, upper_rows = [], [], []
    def interval(row, lower, upper):
        if lower is not None:
            lower_rows.append(({j:-v for j,v in row.items()}, -lower))
        if upper is not None:
            upper_rows.append((row, upper))
    ray_angle, ray_offset, circular = {}, {}, {}
    for i in range(n):
        neighbors = [j for j in range(n) if j != i]
        anchor = support[i][0] if i in hull else neighbors[0]
        flip = {j: int(j != anchor and orient[i,anchor,j] < 0) for j in neighbors}
        def compare(j,k):
            if j == k:
                return 0
            return -orient[i,j,k]*(1-2*flip[j])*(1-2*flip[k])
        half = sorted(neighbors, key=cmp_to_key(compare))
        assert half[0] == anchor and all(compare(j,k)<0 for j,k in combinations(half,2))
        around = [j for j in half if not flip[j]] + [j for j in half if flip[j]]
        circular[i] = around
        interval({gap(i,j): 1 for j in half}, 180, 180)
        if i in hull:
            assert all(not flip[j] for j in neighbors)
            low[moment(i)], high[moment(i)] = 0, 180
            for j in neighbors:
                high[cut(i,j)] = 0
        else:
            group = [cut(i,j) for j in neighbors]
            groups.append(group)
            interval(dict.fromkeys(group, 1), 1, 1)
        for position, j in enumerate(half):
            ray_angle[i,j] = {gap(i,k): 1 for k in half[:position]}
            ray_offset[i,j] = 180*flip[j]
            value = dict(ray_angle[i,j]); value[moment(i)] = -1
            if i not in hull:
                for k in around[around.index(j)+1:]:
                    value[cut(i,k)] = 360
            abs_var = {bearing(i,j): 1}
            interval(add_maps((1,value),(-1,abs_var)),None,-ray_offset[i,j])
            interval(add_maps((-1,value),(-1,abs_var)),None,ray_offset[i,j])
        if i in hull:
            interval(add_maps((1,{moment(i):1}),(-1,ray_angle[i,around[-1]])),None,0)
    for i,j,k in combinations(range(n),3):
        if orient[i,j,k] < 0:
            j,k = k,j
        row, base = {},0
        for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]:
            row = add_maps((1,row),(1,ray_angle[a,c]),(-1,ray_angle[a,b]))
            base += ray_offset[a,c] - ray_offset[a,b]
            if circular[a].index(c) < circular[a].index(b):
                base += 360
        interval(row,180-base,540-base)
    for i,j in combinations(range(n),2):
        for u,v,p in facets():
            interval({bearing(i,j):u, bearing(j,i):v},None,p)
            if u != v:
                interval({bearing(i,j):v, bearing(j,i):u},None,p)
    return lower_rows+upper_rows, low, high, groups
