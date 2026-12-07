# The most frequent remaining four-hub support

The strengthened 600-graph catalog has 1,255 viable exact-graph assignments with four vertices of supported degree at least three, distributed among 63 types. The most frequent type is a tetrahedron with one edge subdivided by a turning degree-two line. This accounts for 127 assignments. **69 exact contact graphs admit no other assignment type.** Those 69 remain open.

To obtain the count, suppress each two-valent vertex and mark the resulting connection as turning or nonturning. Retain any direct supported connection of the same pair. Canonicalize each six-entry type under the 24 permutations of its four hubs. For the exclusive count, an exact graph loses exclusivity whenever it has any other admissible support, including supports with more than four hubs. Run `python3 wing_graphs.py --four-hubs` in this directory. The same calculation on the surviving old 541 exact graphs gives 1,139 four-hub assignments, 59 types and the same 127 assignments on this target.

## Four circle parameters, the clearance, and finite roots

Denote the turning line by $F$, its supported parents by $A,B$, and the other two hubs by $X,Y$. The seven supported contacts are $FA,FB,AX,BX,AY,BY,XY$. Fix $F$ by a common rotation. Each of $A,B$ needs just one angle by the [turning-line parameterization](marked_pairs.md), since its closest point on $F$ is the unit foot of $F$ and its normal points to one of two opposite transverse sides.

Each of $X,Y$ contacts both $A$ and $B$. Choose one circle parameter for its signed common normal to $A$. The bearing then solves a quartic by the [two-parent construction](two_parent.md). The identically-zero branch cannot occur. In fact $p_F$ has distance $R$ from both parents, so their line distance is at most $2R$ by the triangle inequality between their two nearest points to $p_F$. Equality would force $p_F$ to be the midpoint of that segment, giving parallel incident normals at $F$. A turning vertex has independent incident normals, hence $\mathrm{dist}(A,B)<2R$. This excludes precisely the exceptional equal-distance fiber for distinct parents. Retain every real projective root, up to four per child, and enforce $XY$ contact and all other clearances.

The remaining equilibrium conditions include
$$
\begin{aligned}
 \det(T_{AX},T_{AY},u_F)&=0,&\quad \det(T_{BX},T_{BY},u_F)&=0,\\
 \det(T_{AX},T_{BX},T_{XY})&=0,&\quad\det(T_{AY},T_{BY},T_{XY})&=0 .
\end{aligned}
$$
They follow at the four trivalent hubs. In particular the reduced metric search uses just four continuous circle parameters plus $R$, with at most sixteen combinations of quartic bearings at each nonsingular base point. The four determinants are necessary. Checking positive edge weights on the entire support can impose further restrictions.

## Why the stress equations matter

A rigorous positive geometric control at $R=\sqrt{2-\sqrt2}$ realizes all seven prescribed contacts, has **all three other distances above $0.86$**, and satisfies the independent-normal condition and positive force-balance condition at $F$. One trivalent torque determinant is nonzero. Thus the five-axis geometry can meet every contact equality and clearance inequality in this template. The remaining obstruction must use equilibrium or other axes of the full packing.

Run `python3 four_hub_control.py` with assertions enabled. The two parent angles, first child normal and center values of the three remaining child parameters are rational half-angle values stored in the replay. The construction enforces $FA,FB,AX,AY$ identically. Let $g$ be the three squared-distance slacks of $BX,BY,XY$. On a rational cube of half-width $10^{-5}$, automatic interval differentiation encloses $Dg$. The exact rational inverse $P$ of a center Jacobian approximation satisfies, in each coordinate,
$$
  |(Pg(x_0))_i|+10^{-5}\sum_j\sup_{x\text{ in cube}} |(I-PDg(x))_{ij}|<10^{-5}.
$$
The map $x\mapsto x-Pg(x)$ thus maps the cube into itself. Brouwer's theorem and invertibility of $P$ give a simultaneous zero of the three slacks. The remaining distances, distinct directions, turn and failed torque equation are strict throughout the cube. The control contains five axes and gives no nine-axis feasible placement.

## Gluing the four local balances

Suppose the three torque directions at each reduced hub span a plane and every pair among its three directions is independent. If any two vertex planes coincide, all four planes coincide. Indeed the two edges to a third vertex would otherwise lie in the one-dimensional intersection of the third plane with the common plane. This violates the independence assumption at that third vertex.

When the four planes are distinct, the local determinant equations already give a common signed stress, unique up to scale. Choose normals $n_i$ to the planes. The edge torque oriented out of hub $i$ has the form $t_{ij}=c_{ij}(n_i\times n_j)$, with $c_{ij}=c_{ji}\ne0$, since $t_{ji}=-t_{ij}$. This also applies to the effective $AB$ edge transmitted through $F$, with the magnitudes absorbed into the effective edge weight. Every three $n_i$ are independent: a dependence of three would make two incident edge directions parallel. Hence the four normals have a unique dependence $\sum_i a_i n_i=0$ up to scale, with all $a_i\ne0$. Set

$$ w_{ij}=\frac{a_i a_j}{c_{ij}}. $$

At hub $i$, the resulting vector sum is $a_i n_i\times\sum_{j\ne i}a_jn_j=0$. Each local equilibrium has a one-dimensional kernel. Any other global stress therefore scales this one at each vertex; equality of the weights on shared nonzero edges forces the same scale everywhere. In particular, if all four local triples separately admit strictly positive weights in their physical orientations, all $w_{ij}$ incident to each vertex have the same sign. Connectivity gives one sign on every edge, so there is a positive global balance. The common-plane and collinear cases are outside this argument.

The [interval certificate](four_hub_fibers.md) excludes 540 complete parent squares and all extensions in a neighborhood of the control. At each trivalent parent the [torque sign tests](four_hub_signs.md) exclude twelve of the 36 unordered bearing-octant pairs for every radius and every parent angle.
