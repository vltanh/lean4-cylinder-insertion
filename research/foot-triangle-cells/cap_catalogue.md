# Additional primary exclusions with three parallel pairs

For nine lines tangent to the unit sphere, the following 148 primary sign classes cannot meet the octagonal clearance in the partition $2+2+2+1+1+1$. Each exclusion covers all assignments of the pairs and every compatible determinant order. Equality at the target is included.

16, 26, 36, 40, 47, 48, 50, 55, 66, 70, 81, 91,
95, 105, 107, 108, 118, 119, 121, 125, 128, 132, 138, 139,
141, 145, 147, 148, 150, 151, 152, 155, 156, 157, 161, 163,
174, 185, 195, 197, 200, 203, 212, 215, 218, 223, 225, 233,
234, 243, 245, 249, 250, 257, 258, 260, 266, 291, 296, 303,
314, 317, 338, 340, 344, 345, 348, 353, 354, 356, 362, 371,
377, 379, 381, 387, 397, 408, 412, 434, 436, 443, 475, 484,
493, 496, 499, 519, 524, 528, 534, 550, 564, 581, 582, 586,
587, 594, 599, 602, 604, 622, 632, 638, 640, 644, 650, 652,
653, 657, 702, 727, 729, 747, 753, 759, 765, 772, 792, 803,
806, 810, 822, 823, 826, 828, 829, 832, 834, 847, 849, 852,
871, 880, 883, 900, 905, 909, 927, 939, 940, 946, 952, 961,
965, 988, 990, 1012.

The independently reconstructed catalogue groups nine vertices into three doublets and three singletons, regenerates all 11,904 direction determinant words used by the projection sieve, and restricts the surviving words to smaller sets of direction groups. The archive records 647 geometric kernels and 21,227 explicit restriction witnesses. For each witness the verifier checks the deleted groups, weakened widths, endpoint choices, orientation changes, reflection, and the resulting determinant word.

The replay tests each grouped assignment for the [homogeneous-eight obstruction](../../classification/homogeneous/proof.md) before canonicalizing its shape. A doublet admits either limiting internal crossing sign, so all eight independent twists may be tested. In class 132 this excludes two additional shapes, `012333-000002000000000` and `012333-000002022000000`, which otherwise leave 2,430 and 266 uncovered words. The other 147 labels also close with this filter disabled. The [source bundle](../../IMPORT_STATUS.md) contains the nonconvex-order certificates used here. Independent enumeration gave all 3,315 eight-point orders. Replaying the 348,824 integer combinations for the 3,314 nonconvex orders covered 23,523,290 assignments.

## A tetrahedron represents four directions

In the cyclic groupings each doublet straddles the next on their common normal. The [seven-line theorem](../cyclic-doublets/README.md) excludes every such grouping at once. There are 2,070 distinct original shapes of type `222333`. Indeed each of its three doublets is straddled by another doublet, and each pair of groups can straddle in at most one direction. Three incoming edges force the directed cycle. The checker inspects the actual edge roles on the full shape.

For other shapes the [four-face verifier](../four-direction-cells/README.md) uses the common-edge sine law between faces of the same tetrahedron. Its angle and clearance intervals include degenerate limits. The [shared-azimuth verifier](../coupled-direction-cells/README.md) applies the same condition on overlapping four-direction subsets, keeping each tangency foot and each shared ray at the same azimuth throughout.

## Pole caps and normalized pair widths

Fix an oriented group direction $u_i$. At a different group $j$ let $h$ be the angular height of its foot on the shared unit normal, and let $s$ be the angle between directions. Then $|u_i\cdot p|=\sin s\cos h$. Indeed the component of $u_i$ in $u_j^\perp$ has norm $\sin s$ and is perpendicular to their common normal. The side of that normal occupied by the foot supplies the sign. With the normal $n$ in increasing group order, $(u_j\times n)\cdot u_i$ is positive for $i<j$ and negative for $j<i$. By the [three-foot cap theorem](../foot-triples/cap.md), at most two feet can have $u_i\cdot p\ge19/25$ and at most two can have $u_i\cdot p\le-19/25$. The checker uses rational trigonometric bounds to certify the height and side ranges for these counts.

When a parallel pair straddles no retained group, both endpoints have the same signed clearance condition against each fixed outside foot. Each condition cuts out a circular arc of length below $208^\circ$. If the minor angle $g$ between the endpoints is below $152^\circ$, each arc contains the entire shorter connecting arc: its other connecting arc would have length greater than $208^\circ$. Move the endpoints along the shorter arc until the angle equals the retained lower floor $m$. This preserves all signed clearances. Applying the operation successively lets each such pair have width exactly $m$ or at least $152^\circ$. Endpoint labels of a nonstraddling pair may then be chosen in increasing azimuth order. Angular records using this normalization apply it before the small rigid group perturbation. On an edge with four equal signs, averaging the four signed inequalities bounds the clearance above by the sum of the norms of the two pair means. For minor angular widths $g_i,g_j$ this is $\cos(g_i/2)+\cos(g_j/2)$. The checker excludes intervals whose upper bound falls below $7653/10000$. For a single outside foot on the same side of both members of a pair, the same averaging bounds the signed projection of the pair mean above by $\cos(g_i/2)$. The outside foot must supply the remaining signed height of at least $7653/10000-\cos(g_i/2)$. For each outside foot on the same side of both endpoints, orient its common normal toward the pair. Every such signed ray makes angle at most $\rho=\arccos(7653/10000-1)<104^\circ$ with both endpoints. If the pair width $g$ is below $152^\circ$, the intersection of the two arcs is a single arc of length $2\rho-g<163^\circ$, since $g\ge45^\circ$ and $360^\circ-g>2\rho$. If the determinant order places the signed rays outside every open semicircle, the pair therefore has width at least $152^\circ$. The checker can raise its width floor before applying the angular test. Some records use the [coarse signed-angle verifier](../additional-doublet-cells/README.md), which combines these width floors with the spherical triangle inequalities and the catalogue’s rational bounds on the signed common-normal projections. Other records use the independent [equatorial deletion and extremal contact arguments](../wide-doublet-cells/README.md).

From the repository root, run

```sh
python3 research/foot-triangle-cells/replay.py --archive cap-certificates.json --workers 4
python3 checkpoint/live_ledger.py
```

The inherited projection certificates and foot inequalities have their own replays, linked in the [original three-foot archive](README.md).
