# Contact times on a four-axis equilibrium

Suppose the six pairs of four nonparallel axes tangent to the unit sphere have a common distance R>0. Assume a positive equilibrium supported on these six pairs. Use the positively dependent direction orientations, the associated face vectors T, and the signed nonzero edge densities x from the four-axis equilibrium reduction. Let p_i be the foot on the unit sphere, u_i the unit direction and p_i+t_ij u_i the closest point on line i to line j. Let n_ij point toward i at this pair.

**Contact-time identity.** For each i a real number k_i satisfies x_ij t_ij=k_i at all three incident contacts. Indeed the torque equation is sum_j lambda_ij t_ij n_ij=0, and lambda_ij n_ij=x_ij T_ij. The three vectors T_ij span the tangent plane to the face and sum to zero. Their space of linear dependences has dimension one. Thus the three coefficients x_ij t_ij agree.

When R<1 each k_i is nonzero. If one vanished, all three closest points on that axis would be its foot. Then for every j distinct from i,

    R² = dist(p_i,line_j)² = 2−2 p_i·p_j−(p_i·u_j)²,

so p_i·p_j >= (1−R²)/2>0. This contradicts sum_j f_j p_j=0 with f_j>0, after taking the dot product with p_i. The positive reactions and equilibrium identity are proved in the four-axis affine work argument. At R=1 the same contradiction holds since the term f_i |p_i|² is strictly positive.

Consequently the four lines may be parametrized as p_i+s w_i with nonzero w_i=k_i u_i. On edge ij both closest points occur at the same time s=1/x_ij. These are times on the respective affine parametrizations, with no assumption concerning physical motion. Dotting their separation with w_i and w_j gives

    x_ij p_i·w_j = |w_j|²−w_i·w_j,
    x_ij p_j·w_i = |w_i|²−w_i·w_j.

**Theorem.** In such a K4 equilibrium at 0<R<=1, the four absolute values |k_i| have multiplicities 1+1+1+1, 2+1+1, or 2+2. In fact no three pairwise equidistant, nonparallel sphere-tangent lines can admit three equal nonzero speeds in a parametrization by each foot for which both closest points on each pair occur simultaneously at nonzero time.

**Proof.** In an equidistant triangle its three directions are linearly independent. Otherwise they lie in a plane with normal n and all three positive distances equal the absolute differences of their three scalar heights in direction n. Three numbers on a line cannot be pairwise at the same positive distance.

Suppose the speeds on such a triangle agree. Scale them all to unit vectors w_i and rescale the pair times accordingly. The two displayed identities give p_i·w_j=p_j·w_i. The unique linear map S with S w_i=p_i is symmetric, since the alternating form of S vanishes on the basis pairs. Let lambda_j be its real eigenvalues. In an orthonormal eigenbasis, all three w_i solve

    sum_j w_ij²=1,   sum_j lambda_j w_ij²=0,   sum_j lambda_j² w_ij²=1.

A scalar eigenvalue is impossible by the second and third equalities. If S has just two distinct eigenvalues, write S=aI+b nn^T with unit n and b nonzero. The axial coordinate n·w_i has constant square since a+b(n·w_i)²=0. There are at most two possible signed values. On the line with direction w_i, the point p_i−a w_i=b(n·w_i)n depends only on that signed value. Two of the three lines intersect there.

If S has three distinct eigenvalues, the displayed three equations have an invertible Vandermonde coefficient matrix for the coordinate squares. The coordinate magnitudes of w_i are the same on all three lines and are all nonzero by independence. Thus the three directions are obtained by componentwise sign flips from a common vector w, and their feet by the same flips from p=S w. If a pair of sign patterns differs only in coordinate j, the points at time −lambda_j coincide. Opposite sign patterns would be parallel. Thus every pair flips exactly two coordinates and leaves one fixed. The three pairs leave three different coordinates fixed because two edges with the same pair of sign flips and a common vertex would have identical opposite endpoints.

Write v=p×w. For a pair leaving coordinate j fixed, direct calculation of its distance gives

    R = 2 |v_j|/sqrt(1−w_j²).

For example the cross product of (w_1,w_2,w_3) and (w_1,−w_2,−w_3) equals 2w_1(0,w_3,−w_2), while their feet differ by (0,2p_2,2p_3). Sign changes of the reference frame preserve the absolute values. Summing the three squared equations yields R²=2 since |v|=|p|=|w|=1 and p·w=0. Orthogonality v·w=0 now requires one of the three positive numbers |w_j| sqrt(1−w_j²) to equal the sum of the other two. Each obeys a strict triangle inequality. With A,B,C the three positive coordinate magnitudes, for example,

    A sqrt(B²+C²) < AB+AC < B sqrt(A²+C²)+C sqrt(A²+B²).

This proves the theorem. The exclusion is conditional on a four-axis equilibrium for its application to nine lines. It makes no decision about a whole nine-axis chirality class.

## Uniform separation from three equal speeds

Let a sequence of positive K4 equilibria have clearances in a fixed compact subinterval of (0,1). If the ratio of the smallest to the largest speed on some fixed triple tends to one, then, after dividing all four velocities by that largest triple speed and passing to a subsequence, **all four velocities converge to one and the same oriented unit vector**. In a nine-axis arrangement at the threshold this gives a uniform epsilon>0 such that the smallest-to-largest speed ratio on each K4 triple is at most 1−epsilon.

First pass to limits of all unit feet, oriented directions, and clearance R. Each pair of limiting feet is separated by at least R, since this holds before the limit. An encounter time may be computed as

    s_ij = −(p_i−p_j)·(w_i−w_j)/|w_i−w_j|².

This follows by dotting the closest-point separation with w_i−w_j. The formula also holds after rescaling all speeds. In particular times are bounded when two bounded limiting velocities differ. For a nonparallel pair of unit limiting velocities this lets us take the limit in the scalar identities of the previous section, obtaining p_i·w_j=p_j·w_i.

For such a nonparallel equal-speed pair, the unique half-turn carrying w_i to w_j carries p_i to p_j. For a direct proof put a=(w_i+w_j)/|w_i+w_j| and b=(w_i−w_j)/|w_i−w_j|, and choose n perpendicular to them. Write w_i=c a+s b and w_j=c a−s b with c,s positive. Orthogonality gives p_i=A(s a−c b)+B n and p_j=C(s a+c b)+D n. Scalar symmetry gives A=C. Unit norms give D=±B. Positive clearance equals |B−D|, so D=−B. This is exactly the half-turn about a.

If limits of the triple have distinct nonparallel directions, all three clearances and times pass to the limit. Three directions in a single plane cannot be pairwise equidistant. In the independent case the theorem above excludes the limit. If two limiting velocities are the same u and a third v is nonparallel to u, the half-turn from u to v would take two distinct feet to the same third foot. If two are u and −u and v is nonparallel, the time on the first pair tends to zero by the encounter-time formula and the fact that both feet are perpendicular to u. Denote their feet by p_0,p_1 and the third by p_2. Thus |p_0−p_1|=R. The scalar identities give (p_0+p_1)·v=0, so p_0+p_1 is parallel to the unit normal n of u,v. This sum is nonzero since R<1. The two half-turns imply p_0·n=p_1·n=−p_2·n and R=2|p_0·n|. Hence 4−R²=|p_0+p_1|²=R², impossible here. This proves that all three limiting directions are parallel, with unit velocities of the form ±u.

We next show the fourth limiting direction is parallel as well. Suppose it is a nonparallel direction v, and let n be a unit vector perpendicular to u and v. All three feet belong to the unit circle in the plane u-perp.

* If the fourth speed has a finite positive limit, call its vector w. Encounter times on all three edges to the fourth have finite limits. At least two triple velocities agree, say they are u. Their encounter times obey s(1−u·w)=p_4·u. If the coefficient vanishes, p_4 is perpendicular to both u and w, so p_4=±n. Each of the three feet has projection on n differing from the projection of p_4 by R. The bound |p_i·n|<=1 fixes which of the two signs occurs. One fixed projection on n allows at most two points on the unit circle. If the coefficient is nonzero, the group of velocities u shares a time s. Each of its feet has the form p_4+s(w−u)±R n. This allows at most two. If the third has velocity −u, its encounter times with both of these two tend to zero. Its foot consequently lies at distance R from both points, which are 2R apart. It must be their midpoint, of norm strictly less than one.
* If the fourth speed tends to zero, the three closest points on that axis tend to its foot p_4 since encounter times remain bounded. All three limiting parallel lines have distance R from p_4. Their equatorial feet lie on a circle of radius R centered at the projection of p_4 onto u-perp. Its intersection with the unit circle has at most two points since R<1.
* If the fourth speed tends to infinity, all three encounter times tend to zero by the displayed formula. The closest points on the triple tend to their feet. The three closest points on the fourth stay bounded since each is at distance R from one of these feet. Their limits lie on the fourth line and also in u-perp, because their displacements from the equatorial feet are parallel to n. If the fourth line intersects that plane once, it permits at most two feet, at opposite displacements of length R. If the fourth line lies in the plane, p_4=±n and the fixed-projection contradiction applies again.

It remains to check signs and relative speeds when all four directions are parallel. A pair with distinct finite limiting velocities (including a zero limiting velocity) has limiting encounter time zero because its feet are perpendicular to the common direction. Its two feet are then at distance R. If the fourth speed tends to infinity the encounter times tend to zero and the closest-point displacements are perpendicular to the limiting common direction. Its closest points tend to its foot as well, because any subsequential limit on the fourth line with zero axial coordinate is that foot. Thus, unless the fourth speed tends to one, all three feet of the triple are at chord distance R from the fourth foot. A point on the unit circle has at most two neighbors at a specified chord distance R>0. Therefore all four speeds tend to one.

For opposite limiting velocity signs, the same zero-time argument requires chord distance R across every pair of opposite signs. A split into 1+3 signs is impossible by the two-neighbor argument. For a split into 2+2, both points of one group lie on the perpendicular bisector of the other chord. This line passes through the origin and meets the unit circle in an antipodal pair. Two antipodal points both at distance R from a unit foot would give R²=2. Hence all limiting signs agree.

At the insertion threshold feasible witnesses are closed under limits because distance between two axes is an infimum of continuous distances between their parametrized points. The limiting nine-axis configuration would have four parallel axes, already excluded at this threshold. Thus the asserted epsilon exists. This proof gives no numerical value for epsilon, and without the nine-axis embedding it leaves open the boundary in which all four normalized velocities approach one another.
