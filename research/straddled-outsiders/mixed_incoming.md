# A wide pivot with one incoming pair and one homogeneous pair

Label the three parallel pairs A, B and P and the singleton groups 3, 4 and 5. The [registry](check_two_incoming.py) gives the six-direction determinant words. The pair A straddles nobody, B straddles P, and P straddles exactly two singletons. Denote its one exterior singleton by E.

At octagonal clearance the homogeneous pair A can move along its shorter foot arc to width exactly 45° while preserving all signed clearances. Its original width is below 152° by the seven-exterior theorem. The two endpoints of A have identical crossing signs with each other group, so they may be labelled in increasing phase order. Keeping each pair rigid, make the directions generic at the smaller clearance 7653/10000. [Width normalization](outside.md) · [Direction perturbation](../../classification/geometry/three_pairs/proof.md)

The incoming pair B forces pivot width 2h > 152°. The five exterior axes at P are the two A axes, the two B axes and E. The [exterior capacity theorem](exterior_capacity.md) forces 80.625° < h < 87° and permits at most two positive and three negative outsiders. The endpoints of B have opposite signs. Both A endpoints have the same sign and must be negative. This forces E positive. The seven closed one-degree bands from 80° through 87° cover all possibilities.

The [interval checker](two_incoming.cpp) uses the signed coordinates and pairwise clearance tests of the [two-incoming calculation](two_incoming.md). It enumerates both endpoint assignments for B and both global crossing and determinant senses. The group B has width at least 99° since it straddles P. A candidate box for A must contain a phase difference congruent to 45° or −45° modulo a full turn. Every remaining signed triple of directions obeys the [nested tilt inequalities](../two-pair-refinement/nested_pivots.md). Missing directions use the full interval [0, 1] for the squared sine of their tilt.

After choosing the two exterior pairs, the checker enumerates boxes for each singleton, compares all signed clearances and determinant orders, and bisects the surviving products. The mixed case uses the widths and exterior signs above. The nested displacement constraint for two incoming pairs applies only to that separate calculation. A product that survives at the final resolution causes the calculation to fail.

Run from the repository root.

```sh
python3 research/straddled-outsiders/check_two_incoming.py --mixed --workers 4
```
