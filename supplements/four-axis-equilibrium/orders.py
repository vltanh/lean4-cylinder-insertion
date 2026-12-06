from itertools import combinations, permutations

E = list(combinations(range(4), 2))
F = [[k for k, edge in enumerate(E) if i in edge] for i in range(4)]
VERTEX_ACTIONS = [
    tuple(E.index(tuple(sorted((p[i], p[j])))) for i, j in E)
    for p in permutations(range(4))
]


def perm(order, p):
    edge_permutation = [E.index(tuple(sorted((p[i], p[j])))) for i, j in E]
    return tuple(edge_permutation[k] for k in order)


def canonical_order(order):
    return min(tuple(action[k] for k in oriented)
               for action in VERTEX_ACTIONS for oriented in (order, order[::-1]))


def strict_extremum_at_some_endpoint(levels, edge):
    for face in F:
        if edge in face:
            other = [levels[k] for k in face if k != edge]
            if levels[edge] < min(other) or levels[edge] > max(other):
                return True
    return False


O = set()
strict_count = 0
for order in permutations(range(6)):
    ranks = {edge: rank for rank, edge in enumerate(order)}
    if all(strict_extremum_at_some_endpoint(ranks, edge) for edge in range(6)):
        strict_count += 1
        O.add(canonical_order(order))
assert strict_count == 192 and len(O) == 4

if __name__ == '__main__':
    print(f'{strict_count} of 720 strict orders survive, in {len(O)} orbits')
    for order in sorted(O):
        print(order)
