"""Add necessary long-foot flags from the doublet projection theorem."""
from fractions import Fraction
from itertools import combinations


def constraints(shape, cutoff=Fraction(51, 200)):
    """Use with the footlong{p}x{q} flags and foot azimuths a{p}.

    A physical cross-group pair with dot strictly below cutoff may set its
    long flag. Groups must retain the actual eight-ring within-group widths.
    Cross-group clearances must be at least 7653/10000.
    """
    if not Fraction(51, 200) <= cutoff <= 1:
        raise ValueError("The doublet short-graph bound requires cutoff >= 51/200")
    kinds, tags = shape.split("-")
    edges = tuple(combinations(range(len(kinds)), 2))
    if set(kinds) - set("0123") or set(tags) - set("012345") or len(tags) != len(edges):
        raise ValueError("Invalid shape")
    groups = []
    first = 0
    for kind in kinds:
        size = 1 if kind == "3" else 2
        groups.append(tuple(range(first, first + size)))
        first += size

    def long_flag(p, q):
        a, b = sorted((p, q))
        return f"footlong{a}x{b}"

    lines = []
    for (i, j), code in zip(edges, map(int, tags)):
        role = code // 2
        outer = {0: None, 1: i, 2: j}[role]
        if outer is not None and len(groups[outer]) != 2:
            raise ValueError("Only a doublet can straddle another group")
        for pivot, other in ((i, j), (j, i)):
            if len(groups[pivot]) != 2:
                continue
            p, r = groups[pivot]
            gap = f"(- a{p} a{r})"
            # The minor circular separation is at least 152 degrees.
            wide = (f"(or (and (>= {gap} 152) (<= {gap} 208)) "
                    f"(and (<= {gap} (- 152)) (>= {gap} (- 208))))")
            for q in groups[other]:
                long_pair = f"(or {long_flag(p,q)} {long_flag(r,q)})"
                if pivot == outer and kinds[pivot] != "2":
                    lines.append(f"(assert (=> {wide} {long_pair}))")
                else:
                    lines.append(f"(assert {long_pair})")

        if len(groups[i]) == len(groups[j]) == 2:
            # At most two cross edges are short; each three contain a long edge.
            flags = [long_flag(p,q) for p in groups[i] for q in groups[j]]
            lines.extend("(assert (or " + " ".join(triple) + "))"
                         for triple in combinations(flags, 3))
    return "\n".join(lines)
