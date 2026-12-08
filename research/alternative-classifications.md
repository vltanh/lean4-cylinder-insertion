# Finite covers for nine tangent axes

The target clearance is $d=\sqrt{2-\sqrt2}$. Two reductions can be used together. The first chooses a representative with enough exact contacts to eliminate continuous variables. The second restricts the nine feet in every feasible arrangement. Neither requires a completed interval search.

| Cover | Finite result | What it buys the geometric search |
| --- | --- | --- |
| [Trees of contacts between direction classes](contact-trees/README.md) | 34 trees give 88 parameter families for the four remaining multiplicity patterns | Only 5 families of 16 angles for nine distinct directions. The other rows have 13–15 angles. For a cover independent of earlier sign-cell exclusions use 89 trees and 238 families. |
| [Short chords between tangency points](foot-hulls/path.md) | One path contains all pairs at chord distance at most 0.766, in some labeling | All 28 nonconsecutive pairs have longer chords. The proof excludes cycles, including an eight-cycle with the ninth axis off the cycle. |
| [Short arcs between tangency points](foot-hulls/README.md) | Seven graphs contain all pairs at angular distance at most $\arccos(47/100)$, up to relabeling | At least 23 of the 36 pairs exceed this angle. Each template also specifies 16–22 individual pairs that must exceed it. |
| [Reflected-line distances](reflected-templates/README.md) | 29 minimal spanning graphs | Each specifies 11–15 reflected-distance inequalities. An independent hitting-set enumeration reproduces all 29. |

The labels in these covers are independent. When working on a contact-tree family, a chord test can prune a partial placement as soon as the observed short edges violate the path condition or cannot embed in any of the seven larger templates. Imposing a single labeling on both reductions requires a separate simultaneous embedding check.

A concrete starting family is the path tree with nine distinct directions. Its last bearing admits exact univariate tests of degree at most four once the preceding parameters are fixed. A positive control constructs all nine cyclic contacts at clearance $3/4$. The foot-based tests also exclude full neighborhoods around 49 hull examples while allowing all bearings. These checks do not yet cover the full continuous domain of even one all-skew tree at $d$. Reproduction commands and precise boundary conditions are in the linked notes.

## Closures and restrictions at the target

The [three-doublet certificates](reflected-doublet-cells/README.md) exclude whole sign labels across every placement and determinant order. The [live ledger](../checkpoint/live_ledger.py) incorporates the exclusions.

The [closest-foot pair](foot-distance-kernel/README.md) has foot angle below $56.69^\circ$ and direction angle below $35.42^\circ$. Its relative pose has 13 initial closed boxes at side $1/8$. Pair geometry and the global Fourier bound exclude five boxes. A [moment bound on the seven other lines](foot-distance-kernel/anchored-moment/README.md) excludes boxes 2, 4, 7, 8 and 9, leaving boxes 0, 1 and 3 open. The [direction-cap exclusions](direction-caps/README.md) force at least 29 of the 36 foot chords to exceed 0.7686. [Two-cap constraints](direction-caps/two_caps.md) further restrict the singleton directions when the closest pair belongs to two different doublets.

For a maximizing arrangement with nine distinct directions, [positive equilibrium rules out every support block with only three vertices of degree at least three](contact-trees/three_hubs.md). Of the earlier 732 contact graphs considered as exact graphs, 191 lose all possible positive-support assignments. Restoring the 59 larger graphs needed to cover alternative supports gives 600 spanning templates. The earlier [two-parent parameterization](contact-trees/two_parent.md) uses 10–13 continuous parameters on every one of the 600 templates. The same three spanning tree shapes still suffice. The [four-hub census](contact-trees/four_hubs.md) gives a five-parameter system shared by 69 exact graphs.

For the three-doublet row, the [narrow-doublet sign test](foot-distance-kernel/parallel_signs.md) restricts the branch in which all three chords are below twice the target clearance to 63 of the 1,024 initial sign labels.

A [degree-twelve obstruction](foot-distance-kernel/degree_limit.md) limits the use of uniform scalar rotation kernels. Its 35 relative rotations all have clearance above 0.78007. Their rational weights rule out a uniform target-clearance proof in every degree through twelve.

The [full closest-pair system](foot-distance-kernel/README.md#one-system-for-the-full-closest-pair-domain) covers all three remaining pose boxes and all parallel multiplicities in 23 bounded geometric coordinates after the [last direction is eliminated](foot-distance-kernel/final_bearing.md). For any fixed pose of the second line, the remaining task is to place seven lines simultaneously. The [three-foot inequalities](foot-distance-kernel/triple_cut.md) exclude the explicit 35-pair distribution above. A [different distribution](foot-distance-kernel/local_frame_moments.md) realizes the required moment inequalities even on genuine compatible sets of seven lines.

The [35-pair control](foot-distance-kernel/blocked_extensions.md) isolates a geometric obstruction: after either endpoint of its sole bad pair is removed, every possible ninth line is excluded throughout an explicit neighborhood of the eight retained lines. A shared candidate foot can still pass the [eight point-to-line distance checks](foot-distance-kernel/centroid_instances.md).

The [eight-line energy test](foot-distance-kernel/octet_kernel.md) needs only 21 bounded geometric coordinates. Every hypothetical nine-line packing has an eight-line subset with normalized squared energy at least one. For the stated positive degree-three kernel all 1,840 eligible archived octets and their certified neighborhoods have energy below one. An [eight-line counterexample](foot-distance-kernel/octet_obstruction.md) has squared energy greater than 1.1021 at clearance above the target.
