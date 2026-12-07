# Parallel pairs sharing an exterior sign

The [registry](check_paired_orders.py) covers signed orders of three parallel pairs A, B and P with three singleton outsiders. Write h for half the foot separation at P, in degrees. An exterior foot is positive if it projects above both pivot feet on the common normal oriented toward the midpoint of P, and negative if it projects below them. A pair straddling nobody can shrink to exactly 45° while preserving signed clearances. Its endpoints have identical signs to every other group and may be labelled in increasing phase order. [Projection and width normalization](outside.md)

When B straddles P and A straddles nobody, the five feet exterior to P comprise both A and B pairs and one singleton. Both A feet are negative, the B feet have opposite signs and the one exterior singleton is positive. The exterior capacities give 80.625° < h < 87°. This is the [mixed incoming geometry](mixed_incoming.md).

When A and B both straddle nobody and P straddles all three singletons, the registered [direction determinants](exterior_signs.md) put all four exterior feet on the same side. At h ≥ 76°, neither side can hold four. Below that width, every exterior sign is negative, and a straddled singleton requires h > 49°. The bearing of a negative common normal differs from the midpoint bearing by less than 103.6° − h, so the interval from −56° to 56° covers all such deviations.

For a negative outsider of bearing deviation α and phase deviation ψ, the necessary exterior inequality is cos ψ + cos(h + |α|) ≥ 7653/10000. A solution at 68° ≤ h < 76° therefore also satisfies the inequality at 68°, with the same exterior directions and phases. The [interval checker](paired_order.cpp) rules out the four exterior feet at 68° even before adding the three straddled singletons. It imposes the common signed clearance on all four crossings between the A and B endpoints. Hence the remaining direct search uses the closed bands starting at the integers 49 through 67. [Exterior coordinates and capacities](exterior_capacity.md)

For each band the checker constructs signed boxes for the three singletons and both parallel pairs. It intersects each singleton’s list of compatible pair placements and tests the remaining crossings and direction determinants. The two endpoints of a normalized pair share a bearing and inclination. Their phase windows intersect after a shift by 45°. The checker retains this intersection for the first endpoint, its 45° translate for the second and bisects both windows together. It rejects a cell only after every box product has been excluded. Direction-determinant intervals are cached for triples of direction boxes. These intervals depend on bearings and inclinations alone.

From the repository root, run

```sh
python3 research/straddled-outsiders/check_paired_orders.py --workers 4
```
