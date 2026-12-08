"""Exact finite checks used in the cylinder construction. Run with Python 3."""
from fractions import Fraction as F
from math import factorial

Q = 91
DIGITS = (3, 19, 23, 25, 29, 35, 41, 47, 66, 72, 78, 84, 88, 90)


def check_digits():
    assert len(set(DIGITS)) == 14 and all(0 <= x < Q for x in DIGITS)
    for a in DIGITS:
        for b in DIGITS:
            for t in range(Q):
                if (a - b - t**3) % Q == 0:
                    assert t == 0
    print(f"Passed {len(DIGITS)**2 * Q} modular comparisons.")


def check_taylor():
    # For the chosen inclination f'(h)/c = 6/(5+cos h).
    denom = [F(6)] + [F((-1)**(j//2), factorial(j)) if j % 2 == 0 else F(0)
                       for j in range(1, 7)]
    coeff = [F(1)]
    for k in range(1, 7):
        coeff.append(-sum(denom[j]*coeff[k-j] for j in range(1, k+1))/denom[0])
    assert coeff == [1, 0, F(1, 12), 0, 0, 0, -F(1, 2880)]
    print("The seventh-order coefficient of (f(h)-c*h)/c is -1/20160.")


def check_exponents():
    assert 14**12 > Q**7
    geom_sum = sum(F(1, 5)**i for i in range(3))
    assert 21 / (21 + 4 * F(7, 12) * geom_sum) < F(22, 25)
    assert F(2, Q) + F(32, Q**3) < F(1, 4)
    print("Passed exact exponent and tail-budget inequalities.")


def check_backward_schedules():
    for m in range(1, 2049):
        reverse = [m]
        while reverse[-1] > 5:
            reverse.append((reverse[-1] - 1) // 5)
        levels = list(reversed(reverse))
        steps = [b - 5*a for a, b in zip(levels, levels[1:])]
        assert all(1 <= step <= 5 for step in steps)
        assert all(21*(b-a)-1 >= 12*b for a, b in zip([0]+levels, levels))
        assert 4*sum(levels) == 5*m - levels[0] - sum(steps)
        assert 5**(len(levels)-1) <= m
    print("Passed digit capacities and telescoping identities for 2,048 endpoint schedules.")


if __name__ == "__main__":
    check_digits()
    check_taylor()
    check_exponents()
    check_backward_schedules()
