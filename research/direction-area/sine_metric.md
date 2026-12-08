# Coupling the transverse angles through shared spherical side lengths

Let the distinct unit directions \(u_i\) have no dependent triple. In particular the cross products and triple determinants below are nonzero. Write \(s_{ij}\in(0,\pi)\) for the angle between directions \(i,j\), and let \(a_{i;jk}\) be the angle between the two common normals at \(u_i\). The checker may use the supplement of this angle when a normal was flipped into the ordered half-circle. Either choice has the same sine. The cross-product identity gives

\[
 \sin a_{i;jk}
 =\frac{|\det(u_i,u_j,u_k)|}{\sin s_{ij}\sin s_{ik}}.
\]

Indeed, the norm of \((u_i\times u_j)\times(u_i\times u_k)\) is the absolute determinant, and the two original normal lengths are the two side sines. Introduce one nonnegative variable \(L_{ij}=-16\log_2(\sin s_{ij})\) per side and one nonnegative variable \(D_{ijk}=-16\log_2|\det(u_i,u_j,u_k)|\) per triple. The same values must work wherever their labels occur. At each of a triple's three corners,

\[
  -16\log_2\sin a_{i;jk} = D_{ijk}-L_{ij}-L_{ik}\ge0.
\]

The right side is a linear expression in shared variables. The folded angular coordinates already give \(a\) or its supplement as the difference of two ordered coordinates in \([0,180]\) degrees. For a knot \(t\) in the first quadrant, the code computes integers \(l_t\le -16\log_2\sin t\le h_t\). When \(t\le a\le 180-t\) it imposes the upper bound \(h_t\). When \(a\le t\) or \(a\ge180-t\) it imposes the lower bound \(l_t\). These implications include equality. No uniform lower bound on a side sine or determinant is assumed.

The knot table uses \(3.14159<\pi<3.14160\), monotonicity of sine in the first quadrant, and its alternating Taylor sums through degrees eleven and nine for lower and upper bounds. The terms decrease on the full argument interval. Raising to the sixteenth power and comparing with integral powers of two gives the logarithmic bounds entirely in rational arithmetic. The emitted constraints use linear real arithmetic and Boolean operations.

A configuration at the insertion clearance can be tested on independent triples at the lower rational clearance after the usual small rigid rotations of its direction groups. The signs and within-group widths used by the angular reduction are preserved. An unsatisfiable augmented formula excludes the entire specified direction order. A principal sign class is excluded only when all of its group assignments and orders are exhausted. [Three-doublet cover](../three-doublet-hemispheres/README.md)

The class 874 rational assignment gives a direct test of the new inequalities. Write \(L_{0i}=-16\log_2\sin s_{0i}\). The stored angles in triangles 012, 025 and 015 force, respectively,
\[
 L_{01}-L_{02}\ge19,\quad L_{02}-L_{05}\ge1,\quad L_{05}-L_{01}\ge-10.
\]
Adding would give \(0\ge10\). The exact checker reconstructs these bounds from the rational angles and the same knot table used for case exclusion. [Class 874 replay](verify874.py)
