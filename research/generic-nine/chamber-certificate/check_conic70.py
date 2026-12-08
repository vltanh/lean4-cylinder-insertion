"""Check common-normal inequalities on three archived determinant orders."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from math import factorial, gcd
from pathlib import Path

from check_full_orders import angular_formula, input_words, set_imports

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations(range(9), 2))
EDGE = {pair: e for e, pair in enumerate(PAIRS)}


def certified_caps(bounds):
    # Index i denotes a lower endpoint i/20 degrees. The upper bound on
    # cos(x) uses the alternating Taylor polynomial ending with +x^16/16!.
    lower_pi = Fraction(314159, 100000)
    scale = 10**10
    upper_cos = []
    for i in range(104*20 + 1):
        x = i*lower_pi/(20*180)
        value = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(9))
        upper_cos.append(-((-scale*value.numerator)//value.denominator))
    if any(a < b for a, b in zip(upper_cos, upper_cos[1:])):
        raise ValueError("Cosine upper table is not monotone")
    last = len(upper_cos)-1
    for i, a in enumerate(upper_cos):
        while last >= 0 and 200*(a+upper_cos[last]) < 153*scale:
            last -= 1
        if last < 0:
            break
        for k, l, cap in bounds:
            if min(k, l) < 0 or k*(i+1)+l*(last+1) > 20*cap:
                raise ValueError("Invalid bound on a weighted sum of bearings")


def normal_cuts(orders):
    """Possible global common-normal signs, modulo simultaneous reversal."""
    options = []
    for i, order in enumerate(orders):
        incident = sum(1 << EDGE[tuple(sorted((i, j)))] for j in order)
        choices = []
        for cut in range(8):
            pattern = sum(1 << EDGE[tuple(sorted((i, j)))]
                          for j, (rank, outgoing) in order.items()
                          if (rank < cut) ^ (outgoing < 0) ^ (i > j))
            choices.extend((pattern, incident ^ pattern))
        options.append((incident, choices))

    def extend(i, seen, signs):
        if i == 9:
            yield signs
            return
        incident, choices = options[i]
        for pattern in choices:
            if i == 0 and pattern & 1:
                continue
            if (pattern ^ signs) & incident & seen == 0:
                yield from extend(i+1, seen | incident, signs | pattern)

    return tuple(extend(0, 0, 0))


def weighted_cut(mask, word, data, expected_patterns):
    from sectors import frame

    signs = {(i,j): (mask >> (j*(j-1)//2+i)) & 1 for i,j in PAIRS}
    shape = "333333333-" + "".join(str(signs[p]) for p in PAIRS)
    _, orders = frame(shape, word)
    bounds = {tuple(row[4:]) for row in data if row[1] == "bearing"}
    certified_caps(bounds)

    reference = Counter()
    bearing = Counter()
    folded = Counter()
    booleans = Counter()
    constant = 0
    target = []
    for i, order in enumerate(orders):
        by_rank = sorted((k, h*(-1)**signs[tuple(sorted((i,j)))], j)
                         for j, (k,h) in order.items())
        target.append({j: (k, 180*int(h != by_rank[0][1]))
                       for k,h,j in by_rank})

    for weight, kind, i, j, *rest in data:
        if type(weight) != int or weight <= 0:
            raise ValueError("Multipliers must be positive integers")
        if kind == "offset":
            sign, = rest
            if sign not in (-1, 1):
                raise ValueError("Invalid signed offset")
            rank, half_turn = target[i][j]
            amount = sign*weight
            reference[i] += amount
            bearing[i,j] -= weight
            constant -= amount*half_turn
            if rank:
                folded[i,rank] += amount
                booleans[i,j] += 360*amount
        elif kind == "bearing":
            k, l, cap = rest
            bearing[i,j] += weight*k
            bearing[j,i] += weight*l
            constant += weight*cap
        else:
            raise ValueError("Unknown angular inequality")

    def folded_sign(i, j, outgoing, signs_word):
        edge = EDGE[tuple(sorted((i,j)))]
        return (signs_word >> edge & 1) ^ (outgoing < 0) ^ (i > j)

    patterns = normal_cuts(orders)
    if len(patterns) != expected_patterns or len(set(patterns)) != expected_patterns:
        raise ValueError("Unexpected simultaneous circle cuts")
    costs = []
    for pattern in patterns:
        cost = 0
        for i, order in enumerate(orders):
            first = next(j for j,(rank,_) in order.items() if rank == 0)
            base_sign = folded_sign(i,first,order[first][1],pattern)
            for j,(rank,outgoing) in order.items():
                if base_sign != folded_sign(i,j,outgoing,pattern):
                    cost += folded[i,rank]
        costs.append(cost)

    constant -= 180*min(costs)
    constant += 104*sum(abs(value) for value in reference.values())
    constant -= 104*sum(min(0,value) for value in bearing.values())
    divisor = abs(constant)
    for coefficient in booleans.values():
        divisor = gcd(divisor, abs(coefficient))

    def number(n):
        return str(n) if n >= 0 else f"(- {-n})"

    terms = [number(constant//divisor)]
    for (i,j), coefficient in sorted(booleans.items()):
        if coefficient:
            terms.append(f"(* {number(coefficient//divisor)} (ite c{i}_{j} 1 0))")
    return "(assert (>= (+ " + " ".join(terms) + ") 0))"


def verify(archive, root):
    set_imports(root)
    from z3replay import solve

    words = input_words(archive, root)
    records = [("conic", 70, 823), ("integer", 334, 714), ("integer", 761, 887)]
    for family, label, pattern_count in records:
        mask, word = words[family, label]
        data = json.loads((HERE / f"{family}{label}-weights.json").read_text())
        cut = weighted_cut(mask, word, data, pattern_count)
        formula = angular_formula(mask, word, strict=True).replace("(check-sat)", cut+"\n(check-sat)")
        result = solve(formula)
        if result != "unsat":
            raise ValueError(f"{family} order in class {label} returned {result}")
        print(f"Verified the {family} order in class {label} using {len(data)} integer multipliers.",
              flush=True)
    return {(family, label) for family, label, _ in records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--root", type=Path, default=HERE.parents[2])
    args = parser.parse_args()
    verify(args.archive, args.root.resolve())
