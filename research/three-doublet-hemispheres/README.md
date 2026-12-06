# Three parallel pairs at the eight-ring threshold

For the partition $2+2+2+1+1+1$, each sign label in the `targets` field of [certificates.json](certificates.json) is impossible at minimum axis separation $2\sin(\pi/8)$. The statement includes equality, every placement of the three pairs, and coplanar triples of directions.

Rotate the six direction groups independently through small rigid motions. Every cross-group clearance stays strictly above $153/200$, because the original threshold is strictly larger and all the original cross-group axes are nonparallel. The rotations preserve the angular separations inside the three pairs. They can be chosen so every direction triple is independent. The cross-group signs stay fixed. A counterexample at the original threshold would therefore appear in the relaxed angular systems tested below.

## Shared transverse angles

For each pair of directions $u_i,u_j$ with $i<j$, orient their unit common normal $n_{ij}$ along $u_i\times u_j$. Fix the signs of the triple determinants. At group $i$ these signs determine a circular ordering of the five normals through that group and their negatives. Let $z_{i,0}=0,\ldots,z_{i,5}=180$ be the ordered ray positions in one half-turn, in degrees. Membership in an angular sector includes its endpoints in the foot constraints.

Choose a uniform random unit vector $h$. Its projection on each $u_i^\perp$ has a uniform azimuth. Record the joint signs of $h\cdot n_{ij}$, which are nonzero almost surely. Identify the two opposite sign lists. Locally the signs change when the projected azimuth crosses a line perpendicular to one of the five normals. Rotating the azimuth by a quarter turn identifies these five intervals with the successive gaps in the ray positions. A given signed list consequently selects one gap $k_i\in\{0,\ldots,4\}$ at each group.

There are two necessary conditions on the joint lists.

1. The lists at two groups assign the same sign to their shared globally oriented normal.
2. Writing $s_{ij}=\operatorname{sgn}(h\cdot n_{ij})$, for $a<b<c<d$ the three signs $s_{ab}s_{cd},-s_{ac}s_{bd},s_{ad}s_{bc}$ cannot all agree. Indeed the determinants of the projected vectors in the oriented plane $h^\perp$ satisfy the rank-two Grassmann–Plücker identity.

The checker keeps every joint list passing both tests and fixes the sign on one edge by antipodal symmetry. For each retained list $L$, let $w_L$ be 180 times the probability of its antipodal pair. For each group and gap the exact necessary identities are

$$
 w_L\ge 0,\qquad z_{i,k+1}-z_{i,k}
 =\sum_{L:\,k_i(L)=k}w_L.
$$

The local gaps partition the half-turn, so these equations also normalize the weights. Extra combinatorially admitted lists can only weaken the restriction. The same argument applies to a four-group restriction, with three gaps per group. This extends the [random-plane angular argument for the four-doublet partition](../../classification/geometry/four_pairs/proof.md) to the determinant orders used here.

## Antipodal and split-pair restrictions

Let $\delta=153/200$. For a packing of nine axes at clearance $\delta$, form a bipartite graph with copies of the original axes on the left and their images under central inversion on the right. Join $L_i$ to $-L_j$ when their distance is strictly below $\delta$. If a set of $k$ original axes has fewer than $k$ neighbors, retaining this set and every non-neighbor on the right gives at least ten mutually separated sphere-tangent axes. This contradicts the [ten-axis upper bound](../rotation-kernel/proof.md). Hall's theorem gives a perfect matching. The two copies of index $i$ cannot be matched to each other, since the distance is 2.

For skew $L_i,L_j$, take $a=p_i\cdot n_{ij}$ and $b=p_j\cdot n_{ij}$. The original distance is $|a-b|\ge\delta$. An antipodal matching edge requires $|a+b|<\delta$, so $a,b$ have strictly opposite signs. The grouped clearance sign determines which projection is positive. Their signed angular variables in the formula have the same respective signs. For a parallel doublet with minor foot gap $\gamma$, the antipodal distance is $2\cos(\gamma/2)$. An antipodal edge therefore requires $\gamma>135^\circ$, since $2\cos(67.5^\circ)=2\sin(\pi/8)>\delta$.

The adjacency relation is symmetric in $i,j$. Averaging the permutation matrix of a perfect matching with its transpose produces a symmetric matrix of nonnegative edge weights with every row sum equal to one. The matching constraints in the checker retain this necessary condition and the preceding sign and gap consequences for each positive weight.

If an axis of another direction separates two feet in projection, let $A,B$ be the outer feet's angles to their preferred, opposite common normals. Adding their two signed clearance inequalities against the same inner foot gives $\cos A+\cos B\ge2\delta$. The [split-cap constraints](../direction-area/split_caps.py) bound weighted linear combinations of $A,B$ on a certified one-degree grid. Metric records also impose the [shared sine constraints](../direction-area/sine_metric.md). The absolute determinant of each triple determines the sine of its transverse angle at each corner after division by the two incident side sines. One set of side variables must satisfy every triangle. For a strict-angle record, distinct consecutive transverse rays have a strictly positive gap: equality would make the corresponding triple of directions dependent. Every spherical triangle of three independent directions has positive spherical excess, so its three interior angles sum to more than $180^\circ$. Flipping one of the directions supplements the other two interior angles. Thus the sum of any two angles minus the third is strictly less than $180^\circ$. The initial rigid perturbation justifies these strict conditions even when the input packing was degenerate.

The strict-angle records additionally impose positive gaps between different normal rays and positive spherical excess in each oriented direction triangle. Generic perturbation guarantees both strict inequalities for each independent triple, including after reorienting a direction. [Strict-angle tests](strict_angles.py)

## Cover and replay

The [projected-sign classification](../../classification/projected_signs/projection_classification.md) supplies the initial geometric exclusions. The checker regenerates the 1,024 canonical labels and all admissible assignments of the parallel pairs for the selected labels. It canonicalizes the grouped sign data, then generates all 11,904 candidate orders of the twenty triple determinants, modulo global reversal. The [three-pair projection inequalities](../../classification/geometry/three_pairs/proof.md) and [transverse foot-sector inequalities](../three-doublets/README.md) give the remaining tests. A four-group circuit can always be oriented by the signs of its unique dependence. Its four ordered triple signs then have alternating signs, represented by mask 5 up to global reversal. Failure of one such kernel excludes every full grouping and order containing it.

The replay checks exact integer Farkas combinations and runs Z3 on rational linear inequalities with finite Boolean choices. It regenerates both sets of outward trigonometric envelopes. The bundled certificate table records the subset of old and new contradictions used by this cover. Its dependencies are present in this checkout. The proof relies on the cited geometric preprocessing lemmas and on the soundness of the Z3 rational-arithmetic solver. There is no Lean kernel verification for this result.

From the repository root run

```sh
python3 research/three-doublet-hemispheres/replay.py --workers 4
```
