# Four-axis support at the eight-ring clearance

Let four distinct, pairwise nonparallel tangent axes carry a positive equilibrium at their common minimum distance R. At the insertion level, 2 sin(π/8) ≤ R < 2 sin(π/7) < 87/100. The diamond graph of five supported pairs is impossible. With all six pairs supported, exactly one of twelve strict multiplier-order and sign sectors survives the necessary conditions. It has three positive and three negative multipliers and the three negative edges form a path. Allowing equal multipliers leaves three rank/sign orbits in total: one with four distinct levels, one with five and one with six. Existence of an equilibrium in these cases remains open. The restrictions on four-axis support leave the unrestricted nine-axis insertion question open.

The proof is in virial.md and tetra_reduction.md. The last two sections of tetra_reduction.md give the extreme-edge and two-negative arguments that reduce the full strict list from twelve cases to one.

The exact checks use Python 3 and SymPy. Extract the archive and run the following scripts in its directory.

    python orders.py
    python weak.py
    python extremes.py
    python verify_two_negative.py

The two-negative proof uses a polynomial of bidegree (2,2). On the four subsquares all 36 computed Bernstein coefficients are positive and the smallest is 1483/160000. The sign reversal checked by the same script gives the four-negative proof.

Additional calculations for the equal-reaction endpoint families use the following commands.

    python verify_tied_equal.py
    python verify_four_levels.py 1
    python verify_four_levels.py 2
    python verify_pair_reactions.py
