from itertools import combinations, permutations, product

edges = list(combinations(range(4), 2))
signs = (-1, -1, 1, 1, -1, 1)

def sign(number):
    return (number > 0) - (number < 0)

def det_sign(i, k, j):
    l = next(iter(set(range(4)) - {i, j, k}))
    indices = [i, k, j, l]
    return (-1) ** sum(indices[a] > indices[b] for a, b in edges)

def signs_at_columns(rank):
    def value(i, j):
        return rank[edges.index(tuple(sorted((i, j))))]
    columns = [set() for _ in range(4)]
    for (a, b), sigma in zip(edges, signs):
        for i, j in [(a,b),(b,a)]:
            k, l = sorted(set(range(4)) - {i, j})
            columns[j].add(sigma * det_sign(i,k,j) * sign(value(i,k) - value(i,l)))
    assert columns == [{-1},{-1},{1},{1}]

# The two low interior levels may tie, as may the two high ones.
for rank in [(0,1,2,2,1,3),(0,1,2,3,1,4),(0,1,3,3,2,4),(0,1,3,4,2,5)]:
    signs_at_columns(rank)

column = (-1, -1, 1, 1)
retained = []
for beta in product([-1, 1], repeat=4):
    endpoints = [(beta[i] * column[j] * sigma, beta[j] * column[i] * sigma)
                 for (i, j), sigma in zip(edges, signs)]
    if all(max(pair) > 0 for pair in endpoints):
        retained.append((beta,endpoints))
assert retained == [((1,1,1,1),[(1,1),(-1,1),(1,-1),(1,-1),(-1,1),(1,1)])]

# All exceptions would need to be the unique smallest speed.
admissible = 0
for k in product([-1, 1], repeat=4):
    for order in permutations(range(4)):
        if all(k[j]==column[j] or all(order[i]>order[j] for i in range(4) if i!=j)
               for j in range(4)):
            admissible += 1
assert admissible == 48
print('Four rank presentations verified, one transversal sign vector and 48/384 possible strict signed speed orders')

balanced = 0
for k in product([-1, 1], repeat=4):
    for r in permutations(range(4)):
        if any(k[j]!=column[j] and any(r[i]<=r[j] for i in range(4) if i!=j)
               for j in range(4)):
            continue
        if (r[2]>=r[0] and r[3]>=r[1]) or (r[0]>=r[3] and r[1]>=r[2]):
            continue
        balanced += 1
assert balanced == 24
print('24/48 orders survive when the absolute extreme encounter times are within the stated ratio')
