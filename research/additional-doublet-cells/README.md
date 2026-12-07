# Two-doublet exclusions for classes 3, 700 and 903

At $d=\sqrt{2-\sqrt2}$, three additional primary sign classes are impossible for nine axes tangent to the unit sphere with direction multiplicities $(2,2,1,1,1,1,1)$.

| Primary class | Surviving groupings and determinant words after projection |
| ---: | ---: |
| 3 | 14,083 |
| 700 | 26,308 |
| 903 | 14,587 |

The [certificate](certificates.json) covers all 54,978 assignments with 302 geometric restrictions. It uses the [four-direction positive circuit](../four-direction-cells/README.md), [signed interval and extremal-contact tests](../wide-doublet-cells/README.md), [independent placement of the feet on fixed directions](../one-doublet-cells/README.md), and the width bound below. The [seven-direction projection](../two-doublet-coverage/projection-proof.md) regenerates the candidate assignments from each primary class. For each assignment, the cover checks smaller groups of directions, choices of endpoint when a doublet is reduced to a singleton, and the crossing-sign and determinant-sign symmetries.

## A parallel pair that straddles no outsider

Each outsider imposes a single signed cap on the circle of parallel foot positions containing both feet of the pair. Write $W\le 180^\circ$ for the minor angle between the feet. Each cap has half-width $B<104^\circ$, since $\cos B=y+d\ge -1+d$ for an outsider with signed height $y$. Its complementary arc has length greater than $152^\circ$. If $W<152^\circ$, the complementary arc cannot lie between the two feet on their minor arc. Every cap therefore contains that entire minor arc.

Retain $k=5$ or $6$ outsiders. If $W\ge (8-k)45^\circ$, the common minor arc contains $9-k$ azimuths spaced by $45^\circ$. Together with the outsiders these give nine admissible axes with at least three parallel, excluded by the multiplicity catalogue. Thus $W<(8-k)45^\circ$ or $W\ge152^\circ$.

In the latter case at least one foot is at angular distance at least $76^\circ$ from the center of each signed cap, by the triangle inequality. Its projected height is at most $\cos76^\circ$. The outsider then has $y\le\cos76^\circ-d<-0.501$, giving signed angular height below $-30^\circ$ even after the permitted generic perturbation. The [bound implementation](homogeneous.py) checks the trigonometric constants by rational Taylor bounds.

Run `python3 research/additional-doublet-cells/replay.py --workers 4` from the repository root.
