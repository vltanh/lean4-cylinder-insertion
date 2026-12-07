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

## Two exterior pairs with opposite signs

The two `OPPOSITE_WIDE` orders have a pivot P straddling two singletons. A second pair Q straddles two singletons and neither pair straddles the other. A third pair A straddles nobody. The determinant orders put the five exterior feet in a 2+3 split, so 80.625° < h < 87°. The capacity for positive feet is two in this range. Both endpoints of each exterior pair have one sign at P, so A and Q have opposite signs and the exterior singleton is negative. The checker tries both assignments of signs to A and Q, normalizes A to 45°, and enforces the 99° lower bound for Q. The registry explicitly swaps P and Q and reconstructs all determinant bits in the solver's coordinates. The differing singleton crossing and determinant signs are left free in the joint computation.

For `OPPOSITE_NORMALIZED`, P straddles all three singletons and A and B straddle nobody. The direction order gives a 2+2 split, so A and B have opposite signs and h > 80.625°. The checker normalizes both pairs to 45° and covers the ten integer bands up to 90°.

## Two homogeneous pairs of four negative exterior feet

The [negative-pair checker](negative_pairs.cpp) applies to every projected word in which P straddles three singleton directions, the other two pairs straddle nobody, and a reference singleton gives the exterior sign count 0+4. The four negative feet force h < 68° by the exterior calculation above. No other sign in the projected word is required. The checker enumerates compatible placements of two 45° pairs and three straddled singletons throughout each band from 49° to 68°. The four crossings between the two pairs must have one common sign. At each singleton the two crossings to either pair must also have one common sign. Every pair of singletons must meet the clearance. Reflection in the plane of the two pivot feet exchanges the straddled branches while preserving the exterior signs. The checker may therefore choose two positive-branch singletons and any third branch. The normalized pairs may also be interchanged. Candidate pair placements first receive a bounded-depth refinement. Each complete tuple then undergoes joint bisection on its widest independent coordinate until an interval inequality excludes it. The angle grid returns an unresolved result on a surviving narrow box.
