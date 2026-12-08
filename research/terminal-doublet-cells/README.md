# Two-doublet classes 6 and 681

At clearance $d=\sqrt{2-\sqrt2}$, neither primary sign class can occur for nine tangent axes with two parallel pairs.

| Class | Surviving grouped crossing signs and determinant words |
| ---: | ---: |
| 6 | 14,520 |
| 681 | 15,430 |

The [certificate](certificates.json) covers all 29,950 assignments from the seven-direction projection with 360 exact angular restrictions. Most use the [coarse angular, interval and contact arguments](../additional-doublet-cells/README.md). Class 6 also uses the following simultaneous replacement.

## Doubling two singletons

Retain two parallel pairs and three singleton axes. Leave both pairs and one singleton fixed, and let $p,q$ be the two remaining singletons. At $p$, intersect its five signed clearance caps against the fixed axes with the circle arc on which its signed projection toward $q$ equals or improves its present value. Take the lift of every arc through the original foot. Define the analogous interval at $q$ with the sign oriented toward $p$. If both intervals have length at least $45^\circ$, choose two azimuths spaced by $45^\circ$ in each one. Each new axis clears the five fixed axes. On the mutual edge, both endpoints improve their signed contributions, so every new cross-group pair still clears $d$. The two new pairs and the five fixed axes would realize the excluded multiplicity $(2,2,2,2,1)$.

Thus at least one of the two lifted intervals has width below $45^\circ$. If the signed angular height of a pivot along the mutual normal is $h$, its improvement arc has half-width $90^\circ-h$ with the pivot at an endpoint. The two slacks are $0$ and $180^\circ-2h$, in the order determined by the azimuth of the pivot relative to the normal. The slacks vary continuously through a change of side at the arc center. These bounds and the original fixed-outsider slacks persist with the $0.001^\circ$ allowance after a sufficiently small generic rotation. The [replacement checker](../additional-doublet-cells/four_pairs.py) applies the same argument on any five retained groups with enough singleton pivots to bring the number of doublets to four.

Run `python3 research/terminal-doublet-cells/replay.py --workers 4` from the repository root.
