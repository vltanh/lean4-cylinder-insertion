# Two parallel pairs in sign classes 171 and 272

Nine tangent axes at clearance at least $d=2\sin(\pi/8)$ cannot have two parallel pairs and sign class 171. The seven-direction projection enumerates 92,269 frames. The exterior count excludes 130 directly. The restriction checker covers the other 92,139 using 224 inherited exclusions and the 36 terminal systems in the [certificate table](certificates.json).

Class 272 has 189,543 projected frames. Exterior counts exclude 509 directly, and the restriction checker covers the other 189,034. For 21 remaining determinant orders a nonstraddling doublet can be normalized to 45°. The coordinate verifier enumerates its two feet together with all five singleton axes. [Normalized pair proof](coordinate.md)

## Replacing a singleton by a parallel pair

Fix the directions of the two doublets and five singletons in a hypothetical packing. Choose two different singletons $P$ and $J$. Remove both, retaining the two doublets and three singletons. For each of these seven retained axes $Q$, consider all feet on the transverse unit circle of $P$ for which the line in direction $u_P$ clears $Q$ by at least $d$ with the original crossing sign. The projection onto the signed common normal is a cosine of the moving foot azimuth. The feasible set is therefore a closed circular arc containing the original foot of $P$. Lift each arc to the real interval containing the same representative of that foot.

**The intersection of the seven lifted intervals has length strictly below $45^\circ$.** Otherwise choose two azimuths in it separated by exactly $45^\circ$. Their parallel lines have distance $2\sin(22.5^\circ)=d$ and both clear all seven retained axes. Together they form a nine-axis packing with three parallel pairs in six distinct directions. The [completed three-pair row](../three-pair-cells-721-934-970/README.md) excludes every crossing-sign label of that partition.

This argument applies to all 20 ordered choices of $P,J$ in the same configuration. It uses the original clearance, including equality. After applying the existing parallel-width normalization, apply the argument to that normalized configuration before perturbing directions. The [safe-arc inequalities](../wide-doublet-cells/README.md) retain the original angular boundary heights during an arbitrarily small generic rotation of the direction groups. The left and right slacks are continuous at the original foot, including a foot at the center of its arc. There are finitely many choices, so all twenty intersection lengths satisfy the relaxed upper bound $45.001^\circ$ simultaneously in the angular systems.

For slacks $L_Q,R_Q$ measured from the same pivot foot, the intersection has length $\min_Q L_Q+\min_Q R_Q$. The [checker](../two-pair-refinement/singleton_replacement.py) introduces a real number $t$ and requires some $L_Q<t$ and some $R_{Q'}+t<45.001^\circ$. These two disjunctions are equivalent to the bound on the sum of the minima. The seven-direction verifier combines these constraints with the archived angular, side-order and transport inequalities, then regenerates the primary placements and determinant words. It uses rational linear arithmetic.

From the repository root, run

```sh
python3 research/singleton-replacement/replay.py --workers 4
python3 checkpoint/live_ledger.py
```
