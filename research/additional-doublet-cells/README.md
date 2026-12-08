# Two-doublet exclusions for classes 3, 700 and 903

At $d=\sqrt{2-\sqrt2}$, three additional primary sign classes are impossible for nine axes tangent to the unit sphere with direction multiplicities $(2,2,1,1,1,1,1)$.

| Primary class | Surviving groupings and determinant words after projection |
| ---: | ---: |
| 3 | 14,083 |
| 700 | 26,308 |
| 903 | 14,587 |

The [certificate](certificates.json) covers all 54,978 assignments with 302 geometric restrictions. It uses the [four-direction positive circuit](../four-direction-cells/README.md), [signed interval and extremal-contact tests](../wide-doublet-cells/README.md), [independent placement of the feet on fixed directions](../one-doublet-cells/README.md), and the width bound below. The [seven-direction projection](../two-doublet-coverage/projection-proof.md) regenerates the candidate assignments from each primary class. For each assignment, the cover checks smaller groups of directions, choices of endpoint when a doublet is reduced to a singleton, and the crossing-sign and determinant-sign symmetries.

## Angular restrictions in the original frames

For 148 restrictions the [coarse angular checker](coarse_angular.py) uses the certified weighted clearance inequalities from the [angular table](../three-doublets/angular.py). The determinant signs order the signed normal rays at each direction. Within each retained sector, a foot's angular height toward each normal is affine in the azimuth. The checker imposes the spherical triangle inequalities on the directions, the inherited width bounds on doublets, and the signed height ranges used by the catalogue's [sector checker](../three-doublets/star.py). At a straddle the outer foot has signed height at least $31^\circ$ and the inner foot is within $14^\circ$ of the equator. At a homogeneous crossing, the angle to the signed normal has upper bound $100^\circ$, $84^\circ$, $59^\circ$ or $104^\circ$ according as the opposing group has type 0, 1, 2 or 3. The resulting systems are rational and linear within each branch. Each one is replayed in its recorded representation before the relabeling and reflection used by the cover.

## A parallel pair that straddles no outsider

Each outsider imposes a single signed cap on the circle of parallel foot positions containing both feet of the pair. Write $W\le 180^\circ$ for the minor angle between the feet. Each cap has half-width $B<104^\circ$, since $\cos B=y+d\ge -1+d$ for an outsider with signed height $y$. Its complementary arc has length greater than $152^\circ$. If $W<152^\circ$, the complementary arc cannot lie between the two feet on their minor arc. Every cap therefore contains that entire minor arc.

Retain $k=5$ or $6$ outsiders. If $W\ge (8-k)45^\circ$, the common minor arc contains $9-k$ azimuths spaced by $45^\circ$. Together with the outsiders these give nine admissible axes with at least three parallel, excluded by the multiplicity catalogue. Thus $W<(8-k)45^\circ$ or $W\ge152^\circ$.

In the latter case at least one foot is at angular distance at least $76^\circ$ from the center of each signed cap, by the triangle inequality. Its projected height is at most $\cos76^\circ$. The outsider then has $y\le\cos76^\circ-d<-0.501$, giving signed angular height below $-30^\circ$ even after the permitted generic perturbation. The [bound implementation](homogeneous.py) checks the trigonometric constants by rational Taylor bounds.

Run `python3 research/additional-doublet-cells/replay.py --workers 4` from the repository root.
