# Seven-axis controls for the all-skew class 874 zero word

The Eulerian representative of class 874 has negative edges exactly within the last three labels $6,7,8$. Its mask is 51673825280, entry 874 starting at zero in the output of `checkpoint/enumerate_chiralities.cpp --up-to-reflection`. Take determinant word zero, so that every ordered triple of distinct directions with increasing indices has positive determinant. Every restriction of these data to seven axes is geometrically realizable at clearance greater than $0.8335$.

| Number of marked labels retained | Seven-element subsets | Certified clearance |
|---:|---:|---:|
| 1 | 3 | $>0.862273$ |
| 2 | 18 | $>0.867734$ |
| 3 | 15 | $>0.833518$ |

The [rational coordinates](zero-seven.json) specify three rotations per axis. For a parameter pair $(a,b)$ put $C=(a^2-b^2)/(a^2+b^2)$ and $S=2ab/(a^2+b^2)$. The first rotation gives orthogonal horizontal vectors $w=(C,S,0)$ and $l=(-S,C,0)$. Write $z=(0,0,1)$. The second rotation gives $u=Sw+Cz$, and the third gives the tangency foot $p=Cl+S(u\times l)$. All formulas are rational.

The [verifier](check_zero_seven.py) checks the tangent-frame equations, the strict signs of all 35 determinants, and all 21 Plücker signs and squared distances per row. Deleting labels in the nine-axis zero word preserves the order of the remaining indices. Its negative edges still form the clique on the last retained marked labels. The table accounts for all $\binom97=36$ seven-label restrictions, and hence all smaller restrictions too.

In particular, imposing any valid triple- or four-foot cap restriction on such a retained set still permits it. Each retained set also admits the associated condition obtained by choosing extremal foot phases at fixed directions and prescribed senses. Start with the rational witness at the desired lower clearance $d=\sqrt{2-\sqrt2}$. For every foot a signed inequality against a fixed neighbor bounds its projection on the relevant common normal below by $d-1>-1$, so all allowed feet lie inside one azimuth chart. The joint feasible set of feet is compact. Maximize the signed sum of azimuths over that set. If a foot can move in its chosen sense with positive derivative in every active signed inequality, the sum can increase. Thus each foot has an active contact which blocks that sense to first order. All cap restrictions continue to hold at the extremum. The witnesses for different retained sets are independent.

Run `python3 check_zero_seven.py` to replay all comparisons.

An independent [eleven-edge inequality](regular_cone.md) excludes a neighborhood of the regular conical nonagon for arbitrary feet. At a common inclination and with consecutive exceptional vertices, the certified clearance is at most $0.705307$ at the regular azimuths and $0.735804$ with independent azimuth errors up to one degree.

## Eight axes with one negative pair

There is an all-skew family in the eight-label zero word with just its final pair negative whose minimum clearance tends to $d=\sqrt{2-\sqrt2}$. It meets every fixed smaller clearance for sufficiently small positive parameter values. This covers the three deletions of a marked label at every such threshold.

Let $P_0,\ldots,P_7$ be the equatorial feet of the regular unit octagon in counterclockwise order, starting at $(1,0)$. Let $J$ rotate the horizontal plane counterclockwise through $90^\circ$. Starting with $v_0=0$, set
\[
 v_{i+1}-v_i=2c_i J(P_{i+1}-P_i),\qquad
 (c_0,\ldots,c_7)=(-20,40,1,89,1,1,-20+39\sqrt2,50+21\sqrt2).
\]
The polygon of velocities closes. Give the axes directions $(\epsilon v_i,1)$, normalized, and take their unit feet to be the normalized orthogonal projections of $(P_i,0)$ to the respective perpendicular planes. For $\epsilon>0$, the oriented determinant of any increasing triple in the order $(2,3,4,5,6,7,1,0)$ has the strictly positive sign of the corresponding planar velocity determinant. The common normal of lines $i,j$ tends to $J(v_j-v_i)/\lVert v_j-v_i\rVert$. Its signed clearance therefore tends to
\[
 D_{ij}= (P_i-P_j)\cdot J(v_j-v_i)/\lVert v_j-v_i\rVert.
\]
[Exact arithmetic in $\mathbb Z[\sqrt2]$](check_one_defect_limit.py) checks $D_{01}<0$ and all other signs positive. It checks $D_{ij}^2=d^2$ precisely on the eight edges of the octagon and $D_{ij}^2>d^2$ on the other 20 pairs. Continuity of each signed clearance proves the claim. This limiting construction does not certify an eight-axis witness at $d$.

Run `python3 check_one_defect_limit.py` for the 56 determinant signs and 28 clearance inequalities.

For the other six eight-label deletions, the [projective direction cap theorem](projective_cap.md) excludes an angular radius of $\arctan(1/29)$ about every unoriented pole. Tracking the gaps of the eight projected feet increases the excluded radius to $\arctan(1/20)$. A direct turn argument proves the corresponding oriented statement at slope $1/100$. [Gap calculation](projective_gap_cap.md) · [Oriented proof](negative_triangle_cap.md)
