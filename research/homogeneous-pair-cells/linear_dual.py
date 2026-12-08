"""Recover a nonnegative Farkas combination from its supporting row numbers."""
from fractions import Fraction


def coefficients(rows, target):
    """Solve the coefficient equations on the supplied support, using exact elimination."""
    equations = {}
    for i, row in enumerate(rows):
        for variable, coefficient in row.items():
            if variable and coefficient:
                equations.setdefault(variable, {})[i] = Fraction(coefficient)
    for v in target or {}:
        if v:
            equations.setdefault(v, {})
    system = [(row, Fraction((target or {}).get(v,0))) for v,row in equations.items()]
    if target is None:
        # A positive sum of constants is invariant under scaling the combination.
        system.append(({i:Fraction(1) for i in range(len(rows))}, Fraction(1)))
    substitutions = []
    while system:
        sizes = [len(row) for row,_ in system]
        pivot_row = sizes.index(min(sizes))
        row, right = system.pop(pivot_row)
        if not row:
            if right:
                return None
            continue
        pivot = min(row, key=lambda i: sum(i in other for other,_ in system))
        factor = row.pop(pivot)
        row = {i:-v/factor for i,v in row.items()}
        right /= factor
        substitutions.append((pivot,row,right))
        updated = []
        for other, other_right in system:
            coefficient = other.pop(pivot, 0)
            if coefficient:
                for i, v in row.items():
                    value = other.get(i,0) + coefficient * v
                    if value:
                        other[i] = value
                    elif i in other:
                        del other[i]
                other_right -= coefficient * right
            updated.append((other,other_right))
        system = updated
    solution = [Fraction(0)] * len(rows)
    for pivot, row, right in reversed(substitutions):
        solution[pivot] = right + sum(v*solution[i] for i,v in row.items())
    return solution


def proves(rows,target):
    weights = coefficients(rows,target)
    if weights is None or any(w < 0 for w in weights):
        return False
    # Check the combination directly, independently of the elimination code.
    combined = {}
    for w,row in zip(weights,rows):
        for k,v in row.items():
            combined[k] = combined.get(k,0) + w*v
    constant = combined.pop('',0)
    if any(combined.get(k,0) != (target or {}).get(k,0)
           for k in combined.keys() | (target or {}).keys() - {''}):
        return False
    return constant > 0 if target is None else constant >= target.get('',0)
