# Four-axis equilibrium excludes the diamond

Consider four pairwise nonparallel, unit-sphere-tangent axes. Suppose their minimum distance is positive R and a strictly positive equilibrium is supported on the five edges of a diamond (K4 with one edge deleted). Denote the two degree-three vertices by A and B and the two degree-two vertices by C and D. The supported clearance is R. No such equilibrium exists for R<1. Additional axes or unsupported equalities do not affect this statement when all positive weights are on the four-axis component.

## Affine work identity

Write pᵢ for the unit foot and uᵢ for a unit direction. On edge ij let nᵢⱼ be the unit vector pointing from the closest point of j to the closest point of i, and write qᵢⱼ=pᵢ+tᵢⱼuᵢ. Then nⱼᵢ=−nᵢⱼ and qᵢⱼ−qⱼᵢ=R nᵢⱼ. With positive weights λᵢⱼ, set Fᵢ=Σⱼλᵢⱼnᵢⱼ. Torque balance gives

    0 = pᵢ × Fᵢ + uᵢ × Σⱼ λᵢⱼ tᵢⱼ nᵢⱼ.

The first term is parallel to uᵢ, because Fᵢ and pᵢ are perpendicular to uᵢ. The second term is perpendicular to uᵢ. Both vanish. Therefore Fᵢ=fᵢpᵢ and Σⱼ λᵢⱼ tᵢⱼ nᵢⱼ=0. Summing the forces yields Σᵢ fᵢpᵢ=0. Multiplying the force equations by the closest-point positions and summing the oriented endpoints gives

    Σᵢ fᵢ pᵢpᵢᵀ
      = Σᵢ Σⱼ λᵢⱼ nᵢⱼ qᵢⱼᵀ
      = R Σᵢ<ⱼ λᵢⱼ nᵢⱼ nᵢⱼᵀ.

Taking traces shows Σ fᵢ=R Σ λᵢⱼ. Every triangle of R-contacts has independent directions. If those directions lay in a plane with normal v, its three pair distances would be the three pairwise differences of scalar heights in direction v, all equal to the same R>0, which is impossible. The three normals for any such triangle are therefore independent. The diamond and K4 both contain a triangle, so their normal second-moment matrix above is positive definite.

Consequently the 4×4 matrix Σᵢ fᵢ(pᵢ,1)(pᵢ,1)ᵀ is positive definite: its mixed block vanishes, its scalar block is positive and its spatial block is positive definite. There are exactly four terms. The four lifted foot vectors must be linearly independent, and congruence with the resulting square invertible matrix shows fᵢ>0 for every i. In particular, the four feet form a tetrahedron containing the origin in its strict interior. This also holds for a four-vertex K4 support.

## Contradiction for the diamond

At each of C and D the two common normals are linearly independent by the triangle argument. Its equation Σⱼλᵢⱼtᵢⱼnᵢⱼ=0 forces both closest points to be its foot. For i in {C,D} and j in {A,B}, the distance from pᵢ to line j is therefore R. Its squared value is

    R² = 2−2 pᵢ·pⱼ−(pᵢ·uⱼ)².

Since |pᵢ·uⱼ|≤1, every one of these four cross dot products is at least (1−R²)/2. They are all positive for R<1. Hence

    (f_A p_A + f_B p_B) · (f_C p_C + f_D p_D) > 0.

But the two parenthesized vectors are negatives of one another by force balance, a contradiction.

## Reduction for nine axes

A nonzero torque circulates on each supported edge, so a positive support has no bridge. Restrict it to a leaf block: all noncut vertices still balance and the sum of internal torques over the block is zero by cancellation across its edges. Thus its attachment vertex balances within the block as well. This gives a positive support on a two-vertex-connected subgraph. The independence condition on degree-two vertices applies to this restricted equilibrium. With four vertices the five-edge diamond is now excluded.

Every feasible nine-axis arrangement has clearance strictly below 2 sin(π/7)<1 by the established seven-cylinder noninsertion theorem (any eight of its axes would otherwise violate that theorem). Thus the four-axis diamond exclusion and the common-neighbor tangency bound in stress.md apply to a maximizing arrangement. If two anchors are in contact, every common degree-two neighbor turns: a coplanar triple would have three heights all at mutual distance R. There are then at most four such neighbors. If the anchors are not in contact there are at most five.

Repeating the spanning graph enumeration with these conditions replaces 78 of the previous 410 masks with 109 stricter masks. The resulting 441 covering patterns consist of eight graphs with eleven edges, 273 with twelve, 159 with thirteen, and one with fourteen. A removed mask can still occur as a proper subgraph of a contact graph.

~~~sh
g++ -O3 -std=c++17 block_cover.cpp -o block_cover
./block_cover < spanning_graphs.csv > replay-block.csv
cmp replay-block.csv block_contact_cover.csv
~~~
