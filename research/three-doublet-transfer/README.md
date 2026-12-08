# Transferring angular obstructions between three-doublet configurations

This proof treats nine axes in direction groups of sizes (2,2,2,1,1,1), at the regular octagon clearance \(d=2\sin(\pi/8)\). The `targets` entries of [the transfer archive](certificates.json) and [the direct archive](direct_certificates.json) are sign-class labels. Each listed label has complete coverage over its groupings and direction determinant signs.

Run `python research/three-doublet-transfer/replay.py --workers 4` from the repository root, using Python 3, a C++17 compiler and libz3. The replay regenerates its cosine enclosures, verifies its integer and exact rational contradictions, enumerates the groupings, and checks the final sign-class cover. The angular checks use rational linear arithmetic.

## Projection and angular restrictions

The initial direction enumeration uses [the positive-dependence projection argument](../../classification/geometry/three_pairs/proof.md). A signed four-direction dependence determines the reorientation to a positive circuit. Both signed five-direction extensions are necessary. The projection archive contains integer Farkas certificates and four-direction angular contradictions at the positive-circuit determinant word 5. The six-direction enumeration tests every normalized determinant word allowed by the sign Grassmann–Plücker relations.

For a remaining six-direction word, the witness first retains a specified subset of its direction groups, with bit zero corresponding to group zero. A retained doublet can keep both endpoints with a smaller separation lower bound or keep one endpoint. If the outer doublet of a straddled edge loses one endpoint, the edge becomes segregated and its sign depends on which endpoint remains. Every incident edge must use the same endpoint choice. `restrictions.py` checks all these conditions directly.

The witness then permutes the retained groups, reverses an arbitrary subset of their oriented directions, relabels the two endpoints of selected doublets, and allows a simultaneous flip of crossing signs. A direction reversal changes its incident crossing signs and its incident direction-triple signs. Reordering a triple multiplies its oriented sign by the permutation parity. Endpoint relabeling changes the crossing bit precisely for edges on which that doublet is outer. Negating all contact feet realizes the simultaneous crossing-sign reversal. Global reversal of all oriented directions flips every triple sign and preserves every crossing sign. The checker enumerates these actions and requires that the resulting determinant word equal the checked kernel word. The geometric realizations and angular conventions are also described in [the two-doublet transfer](../two-doublet-coverage/README.md).

The underlying angular inequalities come from [the transverse-foot model](../three-doublets/README.md), [hemisphere and antipodal matching restrictions](../three-doublet-hemispheres/README.md), [the split-doublet caps](../direction-area/proof.md), [spherical sine constraints](../direction-area/sine_metric.md), and [coupled circuit projections](../direction-area/circuit_projection.md). Records that require all nine feet apply only to full six-group patterns with exactly three doublets. Oriented direction groups can be perturbed rigidly to generic position with clearance above \(153/200\), retaining their internal separations and original signs.

A direct record uses the full grouping and its own determinant word. These records use the shared hemisphere and side constraints together with [antipodal conflicts](../four-antipodal/proof.md). Some systems also use determinant magnitudes, circuit projections, or parallel replacement constraints. The cover checks them together with the transferred exclusions on every surviving grouping and word.

## A common spherical side variable

For directions \(i,j\), write \(\phi_{ij}\) for their spherical distance in degrees and \(L_{ij}=-16\log_2\sin\phi_{ij}\). The side-order model uses \(\phi_{ij}\), and the sine-rule model uses \(L_{ij}\). At each knot \(t\), monotonicity gives \(\sin\phi_{ij}\ge\sin t\) when \(t\le\phi_{ij}\le180^\circ-t\), with the reverse inequality outside that interval. Using the same \(L_{ij}\) in both systems imposes these upper and lower bounds on every incident triangle. The checker reuses the rational knot enclosures from the sine-rule proof. [Shared side checker](side_log.py)

## Replacing an endpoint by its antipode

Let the two feet of a doublet have circular separation at most 135 degrees. The antipode of either foot is at least 45 degrees from both original feet, so a parallel candidate through it clears the doublet at \(d\). Among the seven outsiders it must have at least two blockers at distance strictly below \(d\). Otherwise remove one outsider, including the sole blocker if necessary, and insert the candidate. The resulting nine axes contain a parallel triple and at least one further doublet, an excluded partition. [Parallel replacement lemma](../../classification/geometry/replacement.md)

For a particular outsider, write \(a,b\) for the projections of its foot and the original endpoint on their common unit normal. The original distance satisfies \(\lvert a-b\rvert\ge d\), while blocking the antipode requires \(\lvert a+b\rvert<d\). Comparing their squares gives \(ab<0\). The original oriented crossing sign specifies which projection is positive. A blocker therefore contributes a strict pair of linear sign conditions for the corresponding signed heights in degrees. At least two distinct outsiders must satisfy them. A sufficiently small generic rigid perturbation preserves their nonzero projection signs, the doublet width and all needed signed projection clearances above \(153/200\). This proves the cuts used in `slots.py`, including doublet width exactly 135 degrees.

The two arc midpoints of an existing doublet supply further replacement candidates. Each midpoint that clears the original endpoints must have at least two blockers. If both midpoints clear them, their combined blocker set must have at least three members, since they are antipodal and can be inserted together. The [parallel-bisector checker](../direction-area/parallel_bisectors.py) uses rational sine bounds to certify pairs of signed heights that cannot be blockers.

## Measuring side lengths by common hemispheres

For each direction $u_i$, record the sign of $x\cdot u_i$ for a uniformly distributed point $x$ on the sphere. Combine antipodal cells by fixing the first sign positive. A sign pattern has an open cell precisely when its signed directions lie in an open hemisphere. Strict separation characterizes failure by a positive dependence. Carathéodory's theorem supplies a minimally dependent subset of size at most four. Genericity excludes dependences on one, two or three directions. It therefore suffices to test every four-set. Its dependence signs are the alternating complementary triple signs, up to simultaneous reversal. Every admitted strict pattern holds on an open region of positive area.

Give each antipodal cell pair weight 180 times its spherical probability. The weights sum to 180. For directions at angle $\phi$ degrees, the region where their hemisphere signs disagree consists of opposite spherical lunes and has probability $\phi/180$. Thus $\phi_{ij}$ equals the sum of weights of the cells separating $u_i,u_j$. The checker imposes these identities on the shared side-angle variables. [Cell-area checker](side_cells.py).

## Half-side identities

One five-direction kernel uses the spherical half-side identity. For angles $A,B,C$, write $s=(A+B+C)/2$ and let $a$ be the side opposite $A$. Then

$$
\tan^2(a/2)=\frac{-\cos s\cos(s-A)}{\cos(s-B)\cos(s-C)}.
$$

The four factors with the displayed signs are positive. Each is the sine of half of a linear combination of the three angles. Taking logarithms expresses twice the log tangent of a shared half-side as a signed sum of four log-sine variables. The checker compares these logarithms across the incident triangles using outward rational Taylor bounds at twelve knots. [Half-side checker](side_half.py).

For a side \(a\), put \(K=-16\log_2\tan(a/2)\) and \(L=-16\log_2\sin a\). Let \(m=\min(\tan(a/2),1/\tan(a/2))\). Since \(\sin a=2m/(1+m^2)\), the bounds \(m\le\sin a\le2m\) give \(\lvert K\rvert-16\le L\le\lvert K\rvert\). The checker also compares \(K\) with the side angle using the monotonicity of tangent and rational Taylor bounds on the sine and cosine of each half-angle knot. For the supplementary knot, the tangent is the reciprocal and the log tangent changes sign. The inequalities couple the angle, sine-rule and half-side descriptions of the same edge.
