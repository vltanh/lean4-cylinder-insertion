# A common transversal of all six contact normals

Use the notation and hypotheses of [the contact-time argument](contact-times.md) and the surviving three-negative density order of the four-axis supplement. A positive complete four-axis support at insertion clearance has a distinguished oriented line through the origin meeting all six common perpendiculars. It intersects two opposite contact segments in their interiors and meets the other four on specific extensions.

Put W_i=v_i u_i, w_i=k_i u_i and r_i=v_i/k_i. Hence sum_i r_i w_i=0. The radial relation in the tetrahedral reduction is

    f_i p_i = W_i × sum_{j!=i} x_ij W_j.

Dot the sum in this cross product with p_i to obtain zero. The contact-time identity x_ij p_i·w_j=|w_j|²−w_i·w_j now gives, for each fixed i,

    0 = sum_{j!=i} r_j x_ij p_i·w_j
      = sum_j r_j |w_j|² − w_i·sum_j r_j w_j
      = sum_j v_j k_j.

The omitted diagonal contributes zero. Since sum_j v_j u_j=0 is the unique dependence of the four spanning directions, there is a unique z with z·u_i=k_i for all i. All four w_i are projections of z onto their respective directions. In particular |w_i|²=z·w_i, and z is nonzero.

On each edge e=ij the vector x_e p_i−(z−w_i) is perpendicular to u_i and u_j by the scalar contact-time identity. Thus q_ij−z/x_e is a multiple of the common normal n_ij directed toward i. The same holds at the other endpoint. This proves the common transversal, with encounter coordinate 1/x_e. It also gives a planar representation of the directions as the four points u_i/k_i in the plane z·h=1. Their unique affine dependence has coefficients v_i k_i. Their inversions through the unit sphere are the velocities w_i, all on the sphere with diameter [0,z].

## Which segments contain the intersection

Choose the positive direction coorientation so det(W_0,W_1,W_2)>0. This convention is available by reversing all four u_i together, preserving all x values. Label edges as 01,02,03,12,13,23. In the remaining K4 chamber the signs of x are (−,−,+,+,−,+). The increasing edge order is 0,1,4,2,3,5, allowing opposite-edge ties among the two lower interior values or the two upper ones. For distinct i,j and the other two vertices k,l,

    f_i p_i·W_j = (x_ik−x_il) det(W_i,W_k,W_j).

The determinant sign is the parity of the permutation (i,k,j,l) since W_0+W_1+W_2+W_3=0. In particular none of these differences vanishes because each face has three distinct levels throughout the surviving chamber. Checking the twelve entries gives

    sign(sign(x_ij) p_i·u_j) = c_j,     (c_0,c_1,c_2,c_3)=(−,−,+,+).

Let beta_i=(p_i×u_i)·z, and write q_ij−z/x_e=b_ie n_ij. Dot x_e b_ie n_ij=x_e p_i−(z−w_i) with p_i×u_i. Since (p_i×u_i)·n_ij=−sign(x_e) p_i·u_j/sin(theta_ij), one gets

    sign(b_ie) = sign(beta_i) c_j sign(x_e).

Each beta_i is nonzero. If it were zero, all three b_ie at i would vanish and the three pair encounter points of that line would lie on the distinguished line. The distinct values 1/x_e on its incident edges would then make line i the distinguished line through the origin, contradicting tangency.

Since n_ji=−n_ij and q_ij−q_ji=R n_ij, one has b_ie+b_je=R. A sign pair (−,−) is impossible. Testing the sixteen beta-sign assignments leaves exactly (+,+,+,+). For e=ij written with i<j the resulting endpoint signs are

| Edge | sign(b_ie) | sign(b_je) |
|--|--|--|
| 01 | + | + |
| 02 | − | + |
| 03 | + | − |
| 12 | + | − |
| 13 | − | + |
| 23 | + | + |

The intersections on the first and last edges are strictly interior. On those edges each positive b_ie is less than R. Since |q_ij−s z|²=1−2s p_i·z+s²|z−w_i|² at s=1/x_e, their values less than 1 give

    p_0·z, p_1·z < 0 < p_2·z, p_3·z.

Also dist(line_0,Z)+dist(line_1,Z)<=R and dist(line_2,Z)+dist(line_3,Z)<=R for Z the distinguished line. Both interior intersection points have norm at least sqrt(1−R²/4). Indeed the endpoints have norm at least one, and the square norm of any convex combination of two such points R apart is at least 1−R²/4 by the squared-distance identity.

The speed orientations obey one more finite check. For each j, the scalar |w_j|²−w_i·w_j has sign c_j sign(k_j) for every i!=j. If this sign is negative then |w_i|>|w_j| for all other vertices by Cauchy–Schwarz. Thus the sign pattern of the four k matches c except possibly at the unique strictly slowest vertex. Of the 384 strict signed speed orders (24 labeled rankings times 16 sign vectors in the chosen orientation), 48 pass this condition. The sign tests and all four tied/strict presentations of the density ordering are reproduced by transversal_checks.py.
