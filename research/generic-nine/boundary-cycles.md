# Exclusion from the signs on a convex boundary

Let nine lines tangent to the unit sphere have clearance $c$. Write $u_i$ for an oriented unit direction, $p_i$ for its foot and $m_i=p_i\times u_i$. For a skew pair put $W_{ij}=m_i\cdot u_j+m_j\cdot u_i$.

**Theorem.** Select $k=8$ or $9$ lines. Suppose their directions admit orientations in which they form the vertices, in order, of a strictly convex spherical polygon in an open hemisphere. Suppose the $k$ boundary values $W_{i,i+1}$ all have the same nonzero sign, with cyclic indices. If $k=9$, then $c<2\sin(\pi/9)$. If $k=8$, then $c<2\sin(\pi/8)-8\cdot10^{-11}$. The twenty octagon diagonals may have arbitrary signs. The ninth line in the octagon assertion may have any direction. The [PR #4 direction-order audit](https://github.com/vltanh/lean4-cylinder-insertion/blob/08197a02ce7462d86fb8f9ef2cba13d53373a5cc/research/skew-direction-controls/README.md) already used the monochromatic boundary test at the insertion threshold. The explicit octagon deficit here puts this test at PR #6's strict relaxation.

**Proof.** Reflect the configuration if necessary to make the boundary signs positive. For each boundary edge let $h_{ij}$ be the unit tangent at $u_i$ toward $u_j$ along the short geodesic, and let $\theta_{ij}=\arccos(u_i\cdot u_j)$. Its line distance is
$$
 d_{ij}=W_{ij}/\sin\theta_{ij}=m_i\cdot h_{ij}+m_j\cdot h_{ji}.
$$
At vertex $i$ let $\beta_i$ be the exterior angle. Its contribution to the sum of the edge distances is at most
$\lVert h_{i,i-1}+h_{i,i+1}\rVert=2\sin(\beta_i/2)$.
The spherical excess formula gives $\sum_i\beta_i=2\pi-A$, where $A>0$ is the polygon area. Concavity gives
$$
 c\le \frac1k\sum_i d_{i,i+1}
 \le 2\sin\!\left(\frac{\pi}{k}-\frac{A}{2k}\right).
$$
This proves the nine-vertex assertion.

For eight vertices put $d_*=2\sin(\pi/8)$. The derivative of sine on $[0,\pi/8]$ gives $A\le8(d_*-c)/\cos(\pi/8)$. Every triangle of directions in the octagon has area at most $A$. Its sector of the unit ball contains the tetrahedron spanned by the three directions and the origin. Comparing volumes gives $|\det(u_i,u_j,u_l)|\le2A$.

Assume $c\ge d_*-8\cdot10^{-11}>0.7653$. By the [separated-pair lemma](near-parallel.md#a-separated-pair-among-every-eight), some pair has cross product of norm $M>0.139$. Its unit normal $z$ satisfies, for every octagon direction,
$$
 |u_l\cdot z|\le\frac{2A}{M}
 <\frac{16(8\cdot10^{-11})}{(0.139)(0.922)}<10^{-8},
$$
since $\cos(\pi/8)=\sqrt{2+\sqrt2}/2>0.922$. The [eight-direction band exclusion](improved-band.md) contradicts this conclusion. ∎

The rational threshold $s=127031/165974$ satisfies $d_*-8\cdot10^{-11}<s<d_*$. Indeed $P(s)>0>P(s+8\cdot10^{-11})$ for $P(X)=X^4-4X^2+2$, which decreases on $[0,1]$ and vanishes at $d_*$. The [arithmetic replay](check_strengthened_gap.py) verifies these comparisons. For a homogeneous eight, the [existing nonconvex certificate](classes.md) supplies the convexity hypothesis whenever $c\ge153/200$. The boundary assertion itself uses only the geometric estimates proved on paper.

## Checking the hypothesis from signs

Fix a cyclic order and try each boundary sign $e=\pm1$. Put $x_0=1$ and recursively solve $x_ix_{i+1}\operatorname{sign}(W_{i,i+1})=e$, including the closing edge. These are the candidate reversals $u_i\mapsto x_i u_i$. An overall reversal gives the same test. In a generic configuration, the convexity condition is equivalent to all
$$
 x_i x_j x_l\operatorname{sign}\det(u_i,u_j,u_l),\qquad i<j<l,
$$
being equal in the chosen order. Necessity follows by projecting the hemisphere to an affine plane. For sufficiency, orient a normal to the plane of the first and last lifted vectors so all middle vectors have positive dot product with it. Add a sufficiently small positive multiple of the sum of the two endpoint vectors. All vertices are now strictly on one side of the resulting plane through the origin. Affine projection into that hemisphere preserves the common orientation of every ordered triple. Each consecutive edge supports the polygon, so its vertices are in the stated convex order. Both tests use only the pair and determinant signs.

## A mixed boundary pattern in class 773

The following rational frames realize a joint sign pattern excluded by the theorem. The table gives the direction and moment. Their cross product is the corresponding foot.

| $i$ | $u_i$ | $m_i$ |
|---|---|---|
| 0 | $(3,0,4)/5$ | $(48,25,-36)/65$ |
| 1 | $(9,12,20)/25$ | $(-44,-267,180)/325$ |
| 2 | $(0,3,4)/5$ | $(0,-4,3)/5$ |
| 3 | $(-12,9,20)/25$ | $(19,-108,60)/125$ |
| 8 | $(-4,-7,32)/33$ | $(28,16,7)/33$ |

For $i=0,1,2,3$, obtain row $i+4$ from row $i$ by the rotation $(x,y,z)\mapsto(-x,-y,z)$. The first eight directions have height $4/5$ and their horizontal components follow the circle in strictly increasing cyclic order. All 84 triple determinants are nonzero. Among all 36 pairs the negative values of $W$ occur exactly on
$$
03,04,05,06,08,14,24,47,48,58.
$$
In particular every octagon edge is positive. The even-step diagonals $04$ and $26$ have opposite signs. Keeping all boundary edges positive forces a constant switching on the cycle, and making them negative forces an alternating switching. In either case these two diagonals retain opposite signs.

Reversing direction 5 and indexing the vertices in order $(1,2,7,3,6,8,0,4,5)$ gives the catalogue mask $42899079168$, class 773. The example realizes the sign pattern at positive clearance. The theorem excludes every realization having this pattern of edge and triple signs at $d_*-8\cdot10^{-11}$. The PR #4 audit exhibits a signed direction order avoiding all such boundaries in each of the 1,018 remaining classes, including class 773. Consequently this test alone cannot close any additional whole sign class. The checks above can be repeated with `python3 research/generic-nine/check_boundary_example.py` from the repository root.
