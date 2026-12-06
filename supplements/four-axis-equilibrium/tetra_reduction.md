# A finite order split for a four-edge-complete support

Assume four distinct pairwise skew axes support a positive equilibrium on all six pairs at one common clearance R. Let fᵢ>0 denote the radial reactions from `virial.md`. Every triple of directions is independent. Reorient them so Σ vᵢuᵢ=0 with all vᵢ>0. For e=ij write σₑ for the sign giving nᵢⱼ=σₑ (uᵢ×uⱼ)/|uᵢ×uⱼ| and put

    Lₑ=vᵢvⱼ |uᵢ×uⱼ|,       Tᵢₑ=vᵢvⱼ (uᵢ×uⱼ)=σₑLₑnᵢⱼ,
    xₑ=λₑ/(σₑLₑ).

At each i the three Tᵢₑ sum to zero. Opposite sides of a shared edge have reversed vectors. They are the coherent oriented boundary edges of a nondegenerate auxiliary tetrahedron, with faces indexed by the four axes. To see this, give the abstract tetrahedron a coherent face orientation and place its vertices by summing the given edge vectors along paths from one vertex. Every face sum vanishes, so the resulting vertex positions are well-defined. The face planes have normals uᵢ up to signs. They are distinct and span three dimensions. In a nondegenerate tetrahedron the six lengths vary freely in an open set: fix one vertex and form the Gram matrix of its three incident edges from the six squared lengths by the cosine law; positive definiteness is open and a Cholesky factor varies smoothly.

At a contact, (pᵢ−pⱼ)·nᵢⱼ=R. Multiplying by σₑLₑ and summing shows Σ σₑLₑ=0. A single edge cannot have length equal to the sum of the other five, since its own two face neighbors already sum to more. Thus at least two edge signs of each kind occur.

## Order constraint

Torque balance gives fᵢpᵢ=Σₑ xₑTᵢₑ. For a change of the auxiliary edge lengths, transport the associated directions as continuous choices of unit face normals and define pᵢ(t)=ΣₑxₑTᵢₑ(t)/fᵢ with fixed x and f. These trial feet are perpendicular to the directions. Their norms may change in this virtual motion. The derivative of an edge distance is the work of its normal at its closest points. The identities Σ λn=fᵢpᵢ and Σ λtᵢⱼ nᵢⱼ=0 consequently give

    Σ λₑ D′ₑ = Σ fᵢ pᵢ·p′ᵢ.

The identity Σ xₑσₑLₑ(t)Dₑ(t)=Σ fᵢ|pᵢ(t)|² holds throughout the chosen variation by construction and the unchanging signs of the nonzero distances. Differentiating it at the original pose shows R Σ xₑσₑ L′ₑ=Σ fᵢ pᵢ·p′ᵢ. On a triangular face with edges e,a,b one has

    |Σ xₑ Tᵢₑ|² = Σ Lₑ² (xₑ−xₐ)(xₑ−x_b),

by the face closure relation or cosine law. For each endpoint i of e set bᵢₑ=(xₑ−xₐ)(xₑ−x_b). Independence of the six length derivatives now gives

    Aₑ = bᵢₑ/fᵢ + bⱼₑ/fⱼ = R λₑ/Lₑ² > 0.

Every edge must be a strict minimum or strict maximum among the three x values at at least one endpoint. Weak ties may be refined arbitrarily: each already strict comparison remains true. At distinct x, the four incident-face median edges must be distinct. Exactly 192 of the 720 linear orders satisfy this condition. Vertex permutations and reversal of every x reduce them to four order orbits. Reversal corresponds to replacing all feet by their antipodes, which preserves distances, flips every σ, and keeps all radial reactions and weights valid. `orders.py` performs the finite enumeration. With edge labels 0,…,5 corresponding to 01,02,03,12,13,23, the four sorted representatives are

    014235, 014253, 014352, 015243.

For two negative x values the negative edges must be adjacent, and for three they must form a path, as direct enumeration shows. For the forbidden three-edge star this is also immediate from the least positive edge of the complementary triangle: it has a negative and a weakly larger positive neighbor at each endpoint and thus cannot be a strict extremum. A tied order cannot have fewer than four distinct levels; this follows by testing the 32 possible gap vanishing patterns in each listed order.

## Real-algebraic necessary test

Normalize Σ fᵢ=1 by scaling the weights. Scaling the auxiliary tetrahedron allows max x−min x=1. Set zₑ=σₑLₑ/R. The derivative identity gives Aₑzₑ=xₑ. One has Σzₑ=0, sign(zₑ)=sign(xₑ), and J=Σ xₑzₑ=1/R², the last equation following from Σ fᵢ=R Σ λₑ. Thus the common offset of the six x values is determined by their four shape parameters and the three independent radial fractions: each x is its shifted rank coordinate minus their weighted average with weights 1/Aₑ. Every Aₑ must be positive.

The z magnitudes are auxiliary tetrahedral edge lengths up to one common scale. They obey the strict face triangle inequalities and have positive tetrahedral Gram determinant. Unit true feet impose

    Σ_{e incident to i} zₑ² bᵢₑ = fᵢ² J.

Let Bᵢ denote the 6×6 matrix supported on the three incident face edges, with diagonal zₑ² and off-diagonal (z_b²−zₑ²−zₐ²)/2 at (e,a). The six equal-clearance conditions become

    Σᵢ fᵢ⁻¹ Bᵢ x = z.

Indeed Bᵢ is the Gram matrix of the three face edges after dividing their lengths by R. Dotting pᵢ−pⱼ with Tᵢₑ and using fᵢpᵢ=ΣxT gives this formula.

## Complete equal-reaction four-level endpoint calculation

If the four radial reactions are equal and exactly four distinct x values occur, the positive K4 equilibrium is impossible at every clearance. Write the shape-normalized values as 0,p,q,1 before subtracting their common offset, with 0<p<q<1. Enumerating the tie patterns above, now quotienting the patterns themselves by vertex relabeling and reversal of all six signs, gives exactly three level assignments on edges 01,02,03,12,13,23:

    (0,0,q,1,p,1), (0,0,q,q,p,1), (0,p,q,q,p,1).

For Xₑ taken from the relevant tuple and equal reactions, put aₑ=Σ_{i∈e} bᵢₑ, omitting a common positive factor. Clearing all denominators makes the signed auxiliary edge lengths proportional to the polynomials

    Uₑ = Σ_{h≠e}(Xₑ−Xₕ) ∏_{g not in {e,h}} a_g.

None of the a or U values can vanish at a true equilibrium. Thus the common polynomial factors removed in the checkers do not remove a solution. Unit feet require the four expressions Hᵢ=Σₑ Uₑ² bᵢₑ to agree. The contact equations require the six coordinates of (Σ Bᵢ(U))X to be proportional to U. These are polynomial necessary equalities over the rationals. The gap and sign assumptions fix 0<p<q<1.

For the first tuple the two face norm equations from its tied faces factor as differences of squares. The exact specialized elimination in `verify_tied_equal.py` also verifies its sign-reversed presentations. For the second tuple, `verify_four_levels.py 1` projects the remaining face and contact equations. Every projected p value is a zero of one of p, p−1, p+1 or p²+p+1, all nonzero in the open interval. For the third tuple, `verify_four_levels.py 2` derives p+q=1 and p²(1−p)²=1/16 by a rational Gröbner basis. They require p=q=1/2, outside the open region. This completes the four-level statement. It does not require distinct x values to be separated by any fixed positive margin.

For the last rank tuple the exclusion extends to paired radial reactions f₀=f₁ and f₂=f₃, with arbitrary positive ratio. Scale the reciprocal reactions to (1,1,r,r), r>0. Define a=p/[r(1−p)] and b=q/[r(1−q)]. Positivity of A on a p-edge and q-edge requires 0<a<1<b. The same derivation with each face Gram contribution multiplied by its reciprocal reaction gives seven necessary face-norm or pair-contact polynomials. Substitute p=ra/(1+ra), q=rb/(1+rb), clear positive denominators, and discard common factors nonzero on this region. Six resulting equations are linear in r; one is quadratic. Compute their pairwise r-resultants. Reducing over the rational Gröbner basis of the resulting polynomials confirms that
     
    a⁴(a−1)⁴(a+1)⁶(a+3)(a²+6a+1)=0

is necessary, impossible for 0<a<1. The complete exact replay is in `verify_pair_reactions.py`.

## Global extreme edges at R<1

The minimum and maximum x levels are opposite edges of the complete graph, and each occurs only once. To prove this, take a vertex i containing some global minimum edge and some global maximum edge. Call its rank-ordered incident multipliers m,v,M. From the closure of its three face vectors and |pᵢ|=1,

    fᵢ = |(M−v)T_M−(v−m)T_m| ≤ (M−v)L_M+(v−m)L_m.

Here m<0<M by positivity of A and Σz=0. Since bᵢₘ=(v−m)(M−m) and bᵢᴹ=(M−v)(M−m),

    (bᵢₘ Lₘ+bᵢᴹ L_M)/fᵢ ≥ M−m.

The b coefficient at the other endpoint of either global extreme edge is nonnegative, including ties. Applying Lₑ Aₑ=R|xₑ| to these two edges and adding gives R(|m|+|M|)≥M−m, hence R≥1. This rules out adjacent global extrema for the insertion interval. A K4 edge has only one disjoint partner, so both extreme levels must be unique. Of the four full sorted-order orbits, precisely 014235 has disjoint extreme edges. The other three complete orbits and their nine sign-count sectors are excluded. Of the three four-level rank assignments, just (0,p,q,q,p,1) survives this test.

If a vertex has rank values y,y,x on edges with x unique, the radial equation gives pᵢ=nᵢⱼ on the unique edge e=ij, and fᵢ=|x−y|Lₑ. Indeed pᵢ is parallel to nᵢⱼ; its negative sign would make (pᵢ−pⱼ)·nᵢⱼ nonpositive. In particular pᵢ·pⱼ=1−R. If x,y have opposite signs, then bⱼₑ<0 follows from R|x|=|x−y|+Lₑ bⱼₑ/fⱼ. Thus e must be a strict median at j. If they have the same sign, the orientation of pᵢ forces |x|>|y|.

## Two or four negative multipliers are impossible at R≤87/100

The remaining chamber admits the same normalization on reversing every sign. Number the edges 01,02,03,12,13,23 by 0 through 5. Up to relabeling, their shifted x values are (0,A,C,D,B,1) with

    0<A<B≤min(C,D),   max(C,D)<1.

The relative order of C and D is immaterial. In the two-negative sector the actual multipliers are these values minus h, with A<h<B. Reversing and relabeling the four-negative sector gives the same inequalities, including interior weak ties. The edge lengths are L₀,…,L₅.

The sign sum gives L₀+L₁=L₂+L₃+L₄+L₅. At face 2 the strict triangle inequality L₁<L₃+L₅ implies L₀>L₂+L₄. Put s=L₂/L₀, so 0<s<1. The triangle inequalities at faces 0 and 1 then imply

    L₁/L₀<1+s,    L₃/L₀<2−s.

Let U₀ and U₁ be the contributions to L₀A₀ at faces 0 and 1, respectively. The extreme-edge formulas and the face triangle inequality in the preceding section give

    Rh=U₀+U₁,
    U₀=AC L₀/f₀ ≥ AC L₀/[A L₀+(C−A)L₂] ≥ A,
    U₁=BD L₀/f₁ ≥ BD/[B+(D−B)(2−s)].

The two edges 02 and 23 (labels 1 and 5) are the local minimum and maximum at face 2. Their combined positive contribution there is at least 1−A by the preceding face inequality. At face 3, the other contribution to edge 23 is nonnegative, since it is the global maximum. At face 0, the magnitude of the negative contribution to edge 02 is

    A(C−A)L₁/f₀ ≤ (1+s)U₀.

Since x₁<0<x₅, summing their two identities LₑAₑ=R|xₑ| now gives

    (1−R)(1−A) ≤ (1+s)U₀.

Write r=87/100 and suppose R≤r. Set t=B/D in (0,1], H=2−s−(1−s)t. As B≤t and h<B, the positive quantity U₀ is at most

    w=B(r−1/H) ≤ t(r−1/H).

Combining A≤U₀≤w and the preceding inequality forces (1−r)≤(2+s−r)w. Thus

    (1−r)H − (2+s−r)t(rH−1) ≤ 0.

Yet this polynomial is positive throughout the unit square in s,t. The exact replay `verify_two_negative.py` expands it in the tensor Bernstein basis of bidegree (2,2) on each of the four half-size subsquares. All coefficients are ≥1483/160000. The Bernstein basis is nonnegative and sums to one on each subsquare. This proves the exclusion.

Consequently the complete four-axis support, if any exists at the insertion level, has three negative and three positive multipliers in its positively dependent orientation. The negative edges form a three-edge path. Just one signed orbit remains at each of four, five and six distinct multiplier levels, all in strict comparison chamber 014235 or its weak closure.
