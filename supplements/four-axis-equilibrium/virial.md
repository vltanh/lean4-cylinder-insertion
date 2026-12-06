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

At R=1 the same cross dot products are nonnegative. The two weighted sums still cannot be opposites unless they both vanish, which would place the origin on two disjoint edges of an affinely independent tetrahedron. The exclusion consequently holds at this endpoint as well.

## The regular tetrahedron direction case of K4

Scale all six clearances to 1. For four regular tetrahedral directions, coorient and rotate the axes to the four integer directions

    U₀=(1,1,1), U₁=(1,−1,−1), U₂=(−1,1,−1), U₃=(−1,−1,1).

The normalized tangent sphere has radius 1/R. It is the smallest ball meeting the four lines: the functions z↦dist(z,Lᵢ)² are convex, and their gradients at the centre have the strictly positive zero combination supplied by Σ fᵢpᵢ=0. More explicitly, for any displacement z the f-weighted sum increases by Σᵢ fᵢ |proj_{uᵢ⊥} z|², strictly for nonzero z because the directions are distinct. The minimizing centre is unique.

Translate the coordinates until the four new feet √2 Pᵢ sum to zero. This is possible and unique because Σᵢ proj_{uᵢ⊥} is positive definite. The equal-distance equations are linear:

    (Pᵢ−Pⱼ)·(Uᵢ×Uⱼ)=2σᵢⱼ,  Uᵢ·Pᵢ=0,  Σ Pᵢ=0.

Summing shows Σ σᵢⱼ=0, using Σ Uᵢ=0. Up to relabeling and simultaneous sign reversal, the graph of three negative edges must be a star or a path on four vertices. For a star 01,02,03, the four solutions are

    0, (0,1,−1)/2, (−1,0,1)/2, (1,−1,0)/2.

For a path 01,12,23 they are

    (1,−5,4)/12, (−5,−1,−4)/12, (5,1,−4)/12, (−1,5,4)/12.

These are the unique solutions by direct row reduction. Equivalently, with the Uᵢ fixed, the edge equations before the three translation conditions have rank five. A relation on their rows requires at each i that Σⱼ bᵢⱼ Uᵢ×Uⱼ=0. The three vectors have their unique dependence with all three coefficients equal, and connectedness forces a single global coefficient. The three free translations span the kernel. The gauge fixes them.

In the star case the radius-1 ball about the new origin meets all lines, and its boundary contacts only three. Their foot vectors sum to zero, so this is the unique minimum-radius centre. In the path case all four feet have radius √(7/12) and sum to zero, again giving the unique minimum-radius centre. Therefore the star cannot have four strictly positive radial reactions, and the path would require R=√(12/7)>1 even before testing the remaining rotational balances. Neither pattern contributes a regular-tetrahedral-direction K4 equilibrium at the insertion level.
