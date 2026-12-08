# Exact and generic models of the insertion problem

At cylinder radius \(r\), an axis tangent to the sphere of radius \(1+r\) scales to a line tangent to the unit sphere. The original interiors are disjoint exactly when the normalized axis distances are at least \(2r/(1+r)\). For the regular octagonal ring, \(r=\sin(\pi/8)/(1-\sin(\pi/8))\), so the squared threshold is \(2-\sqrt2\).

In a normalized tangent frame let \(p_i,u_i\) be perpendicular unit vectors and let the axis be \(p_i+\mathbb R u_i\). Put \(d_{ij}=p_i-p_j\) and \(w_{ij}=u_i\times u_j\). The pair passes the squared threshold \(q\) exactly when

\[
q\le\lVert d_{ij}\rVert^2,\qquad
q\lVert w_{ij}\rVert^2\le(d_{ij}\cdot w_{ij})^2.
\]

For a skew pair the plane spanned by the directions contains the adjustable part of the point difference. The minimum squared point distance is the squared projection of \(d_{ij}\) onto the perpendicular line through \(w_{ij}\). For a parallel pair the point difference at the feet is already perpendicular to both directions, and its squared norm is the minimum. These are closed inequalities and include contacts at equality. [Lean model and scaling](../../CylinderInsertion/ExactModel.lean) · [Parallel, skew and near-parallel examples](../../CylinderInsertion/Examples.lean)

## Perturbing to generic directions

Let a finite family pass a positive clearance \(d\), and fix \(0<\delta<d\). Coorient each parallel class to a common unit vector \(u\), keeping its feet fixed. For a small angle \(t\ne0\), replace its directions by

\[
u_i(t)=\cos(t)u+\sin(t)(p_i\times u).
\]

The new directions retain unit length and perpendicularity to their feet. Within a parallel class the cross product is

\[
u_i(t)\times u_j(t)=\cos(t)\sin(t)(p_j-p_i)+\sin^2(t)(p_i\times u)\times(p_j\times u).
\]

Thus \(t^{-1}u_i(t)\times u_j(t)\to p_j-p_i\), which is nonzero by positive clearance. The skew distance tends to the original foot chord. The sign of the signed skew distance is constant across the class for small positive \(t\), and it reverses for small negative \(t\). The twist sign can be selected independently for each parallel class. Distances and signed crossing signs for pairs from distinct classes are continuous near the original data because their cross products are nonzero.

For sufficiently small nonzero twists all pairs are skew and every distance is strictly above \(\delta\). Independently rotate each tangent frame by a sufficiently small rotation so that every direction triple is independent. To choose these directions in order, avoid the finitely many lines and planes spanned by the directions already chosen. Their intersections with the sphere have empty interior, so every sufficiently small open neighborhood contains an allowed direction. The connecting rotations can be chosen arbitrarily small. They preserve tangency and the strict separation and sign conditions.

Consequently, an exclusion of every generic nine-axis packing at \(\delta\) suffices for the eight-ring question, including parallel axes, coplanar triples, and exact contacts at the target. This implication uses the same relaxed threshold for the entire generic cover.
