"""Pair-separation cuts derived from small projective direction-cap occupancy."""
from fractions import Fraction
from itertools import combinations


def constraints(shape):
    multiplicity = [1 if c == "3" else 2 for c in shape.split("-")[0]]
    clauses = []
    for count, slope in ((6, Fraction(1, 40)), (7, Fraction(1, 8)),
                         (8, Fraction(2, 7)), (9, Fraction(1, 2))):
        # tan²(D/2) = 3s²/(4+s²). One unit of K is 1/16 log_2.
        ratio = 3*slope**2/(4+slope**2)
        powered = ratio**16
        limit = 0
        while powered*(1 << limit) < 1:
            limit += 1
        for length in range(2,len(multiplicity)+1):
            for groups in combinations(range(len(multiplicity)), length):
                size = sum(multiplicity[i] for i in groups)
                if size < count or any(size-multiplicity[i]>=count for i in groups):
                    continue
                options = []
                for i,j in combinations(groups,2):
                    side = f"halfSide{i}_{j}"
                    options.append(f"(and (< {side} {limit}) (> {side} (- {limit})))")
                clauses.append("(assert (or "+" ".join(options)+"))")
    return "\n".join(clauses)
