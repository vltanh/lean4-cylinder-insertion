"""Exclude four antipodal pairs at clearance 147/200, including equality."""
from fractions import Fraction
from check_circuits import form, solve, tour
from check_kernels import verify

CLEARANCE = Fraction(147, 200)


def main():
    if tour() != [0, 2, 4, 5]:
        raise ValueError('Unexpected tournament representatives')
    for tournament, subdivisions in [(2, 3), (4, 4)]:
        decision = solve(form(tournament, subdivisions, 0, CLEARANCE))
        print('Tournament', tournament, decision, flush=True)
        if decision != 'unsat':
            raise ValueError('The circuit relaxation admits this tournament')
    for tournament, increment in [(0, 42000), (5, 35000)]:
        verify(tournament, CLEARANCE, cap_increment=increment)


if __name__ == '__main__':
    main()
