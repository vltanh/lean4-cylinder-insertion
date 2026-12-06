"""Independently check explicit frame-restriction and relabeling witnesses."""
from functools import lru_cache
from itertools import combinations, permutations, product


@lru_cache(None)
def triples(n):
    return sorted(combinations(range(n), 3), key=lambda t: sum(1 << i for i in t))


@lru_cache(None)
def parse(shape):
    types, codes = shape.split('-')
    n = len(types)
    if not (4 <= n <= 6 and set(types) <= set('0123') and
            len(codes) == n * (n-1)//2 and set(codes) <= set('012345')):
        raise ValueError(shape)
    edges = {}
    for (i, j), code in zip(combinations(range(n), 2), map(int, codes)):
        role, sign = divmod(code, 2)
        outer = None if role == 0 else (i if role == 1 else j)
        if outer is not None and types[outer] == '3':
            raise ValueError(f'Invalid outer endpoint in {shape}')
        edges[i,j] = outer, sign
    return types, edges


@lru_cache(None)
def weakening(shape, mask, variant):
    source, original = parse(shape)
    target, actual = parse(variant)
    keep = [i for i in range(6) if mask >> i & 1]
    if len(source) != 6 or not 0 < mask < 64 or len(keep) != len(target):
        return False
    removed = []
    for i, j in enumerate(keep):
        if source[j] == '3':
            if target[i] != '3':
                return False
        elif target[i] == '3':
            removed.append(j)
        elif target[i] > source[j]:
            return False
    for choices in product((0, 1), repeat=len(removed)):
        endpoints = dict(zip(removed, choices))
        for (i, j), (outer, sign) in actual.items():
            old, bit = original[keep[i], keep[j]]
            if old in endpoints:
                old, bit = None, bit ^ endpoints[old]
            if bit != sign or old != (None if outer is None else keep[outer]):
                break
        else:
            return True
    return False


@lru_cache(None)
def transforms(variant, kernel):
    source, raw = parse(variant)
    target, result = parse(kernel)
    n = len(source)
    if sorted(source) != sorted(target):
        return ()
    order = triples(n)
    doublets = [i for i in range(n) if target[i] != '3']
    images = set()
    for perm in permutations(range(n)):
        if any(source[perm[i]] != target[i] for i in range(n)):
            continue
        cells = {edge: raw[tuple(sorted(perm[i] for i in edge))] for edge in result}
        if any(cells[e][0] != (None if o is None else perm[o]) for e, (o, _) in result.items()):
            continue
        for ends in product((0, 1), repeat=len(doublets)):
            flips = dict(zip(doublets, ends))
            delta = {e: cells[e][1] ^ sign ^ flips.get(outer, 0) for e, (outer, sign) in result.items()}
            for mirror in (0, 1):
                switch = [0] + [mirror ^ delta[0,j] for j in range(1, n)]
                if any((switch[i] ^ switch[j] ^ mirror) != bit for (i,j), bit in delta.items()):
                    continue
                addresses = []
                signs = 0
                for bit, tri in enumerate(order):
                    values = [perm[i] for i in tri]
                    addresses.append(order.index(tuple(sorted(values))))
                    parity = (sum(switch[i] for i in tri) + sum(a > b for a,b in combinations(values,2))) % 2
                    signs |= parity << bit
                images.add((tuple(addresses), signs))
    return images


def proves(shape, word, mask, variant, kernel, certified_word):
    if type(word) is not int or not 0 <= word < 1 << 20 or not weakening(shape, mask, variant):
        return False
    original = triples(6)
    keep = [i for i in range(6) if mask >> i & 1]
    indexes = [original.index(tuple(keep[i] for i in t)) for t in triples(len(keep))]
    restricted = sum((word >> j & 1) << i for i,j in enumerate(indexes))
    full = (1 << len(indexes)) - 1
    for positions, sign in transforms(variant, kernel):
        new_word = sign ^ sum((restricted >> j & 1) << i for i,j in enumerate(positions))
        if certified_word in (new_word, full ^ new_word):
            return True
    return False
