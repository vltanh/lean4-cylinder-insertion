"""Count straddled outsiders of a wide pivot in a nine-axis frame."""
from itertools import combinations


def counts(shape):
    kinds, codes = shape.split('-')
    sizes = [1 + (kind != '3') for kind in kinds]
    if sum(sizes) != 9:
        raise ValueError('The exterior count bound requires nine axes')
    straddled = [0] * len(kinds)
    for (i, j), code in zip(combinations(range(len(kinds)), 2), map(int, codes)):
        if code // 2 == 1:
            straddled[i] += sizes[j]
        elif code // 2 == 2:
            straddled[j] += sizes[i]
    return tuple(straddled)


def impossible_upgraded(shape, word):
    from star import frame

    kinds, codes = shape.split('-')
    total = counts(shape)
    if any(kind == '2' and n < 2 for kind, n in zip(kinds, total)):
        return True
    _, order = frame(shape, word)
    for pivot, kind in enumerate(kinds):
        if kind != '2':
            continue
        straddled = []
        outside = []
        for (i, j), code in zip(combinations(range(len(kinds)), 2), map(int, codes)):
            if pivot not in (i, j):
                continue
            other = j if pivot == i else i
            role, bit = divmod(code, 2)
            if role == (1 if pivot == i else 2):
                straddled.append(other)
                continue
            # Sign of the outsider foot relative to the pivot on the raw
            # increasing-label normal. A pair bracketing the pivot contributes both.
            above = (1 if pivot == j else -1) * (1 - 2*bit)
            outside.append((other, above))
            if kinds[other] != '3':
                outside.append((other, -above if role else above))
        for reference in straddled:
            rank, orientation = order[pivot][reference]
            common = 0
            for other, above in outside:
                position, turn = order[pivot][other]
                # frame() reports the raw-normal ray orientation after multiplying
                # by the sign of the edge order.
                raw_reference = orientation * (1 if pivot < reference else -1)
                raw_other = turn * (1 if pivot < other else -1)
                determinant = raw_reference * raw_other * (1 if rank < position else -1)
                common += int(above * determinant > 0)
            low, high = sorted((common, len(outside) - common))
            if low > 2 or high > 3:
                return True
    return False


def constraints(shape):
    """Use with the polar width and exterior sign variables of outside_occupancy."""
    kinds, codes = shape.split('-')
    first = 0
    groups = []
    for kind in kinds:
        end = first + 1 + (kind != '3')
        groups.append(range(first, end))
        first = end
    clauses = []
    for pivot, n in enumerate(counts(shape)):
        if kinds[pivot] == '3':
            continue
        width = f'ow{pivot}'
        if n < 2:
            clauses.append(f'(assert (< {width} 152))')
        if n == 2:
            clauses.append(f'(assert (or (< {width} 152) (and (> {width} (/ 645 4)) (< {width} 176))))')
        flags = []
        for (i, j), code in zip(combinations(range(len(kinds)), 2), map(int,codes)):
            if pivot not in (i,j) or code//2 == (1 if i==pivot else 2):
                continue
            other = j if i==pivot else i
            flags.extend(f'of{pivot}_{foot}' for foot in groups[other])
        for limit,positive,lower in ((2,True,152), (3,False,152), (2,False,176)):
            for subset in combinations(flags,limit+1):
                tests = (f if positive else f'(not {f})' for f in subset)
                clauses.append(f'(assert (not (and (>= {width} {lower}) (< {width} 180) {" ".join(tests)})))')
    return '\n'.join(clauses)
