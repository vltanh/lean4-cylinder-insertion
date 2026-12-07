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

The [closest-foot pair](foot-distance-kernel/README.md) has foot angle below $60^\circ$ and direction angle below $41^\circ$. After choosing this pair as the first two axes, the second quaternion lies in one of 13 closed boxes of side $1/8$. All seven remaining axes still require a simultaneous extension test. The [direction-cap exclusions](direction-caps/README.md) bound component sizes at three short-chord cutoffs. The [two-parent construction](contact-trees/two_parent.md) uses 10–13 continuous parameters, including the unknown optimal clearance, across the 732 all-distinct maximizing graphs. Three spanning tree shapes suffice for that list.
