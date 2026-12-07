"""Apply the seven-homogeneous-outsider exclusion to a full nine-axis frame."""
from itertools import combinations


def unstraddling(shape):
    kinds, digits = shape.split('-')
    if sum(1 + (kind != '3') for kind in kinds) != 9:
        return ()
    outgoing = set()
    for (i, j), digit in zip(combinations(range(len(kinds)), 2), map(int, digits)):
        role = digit // 2
        if role:
            outgoing.add(i if role == 1 else j)
    return tuple(i for i, kind in enumerate(kinds) if kind != '3' and i not in outgoing)


def impossible_upgraded(shape):
    kinds = shape.split('-')[0]
    return any(kinds[i] == '2' for i in unstraddling(shape))


def narrowed(shape, word):
    """Use after the ordinary simultaneous width normalization."""
    from upgrade_width import upgrade

    kinds = shape.split('-')[0]
    if sum(1 + (kind != '3') for kind in kinds) != 9:
        raise ValueError('The seven-outsider exclusion requires all nine axes')
    stronger = upgrade(shape, word)
    if impossible_upgraded(stronger):
        return '(assert false)'
    result = []
    for group in unstraddling(stronger):
        first = sum(1 + (kind != '3') for kind in kinds[:group])
        width = (45, 99, 152)[int(stronger[group])]
        gap = f'(- a{first+1} a{first})'
        result.append(f'(assert (or (= {gap} {width}) (= {gap} {360-width})))')
    return '\n'.join(result)
