# A narrow band for eight homogeneous directions

Suppose a generic nine-axis packing has clearance at least $q=153/200$ and eight axes whose pair signs can be made equal. Orient the eight coherently and use reflection to make the signs positive. The nonconvex-eight exclusion at $q$ forces their directions onto the boundary of a convex spherical octagon in an open hemisphere. Let $A$ denote its area on the unit sphere. The [cycle inequality](classes.md) for eight vertices gives
$$
q\le 2\sin(\pi/8-A/16).
$$
In particular the area, every triple determinant, and the width of a common band are bounded as follows:
$$
 A<\frac1{300},\qquad
 |\det(u_i,u_j,u_k)|<\frac1{150},\qquad
 \exists\, |v|=1\ \ \forall i\text{ in the eight},\quad |v\cdot u_i|<\frac1{12}.
$$

Indeed, write $d_*=2\sin(\pi/8)=\sqrt{2-\sqrt2}$. On $[0,\pi/8]$ the derivative of sine is at least $\cos(\pi/8)>9/10$. Thus $A\le 8(d_*-q)/\cos(\pi/8)<1/300$, using $d_*<76537/100000$. For the last rational comparison, set $r=76537/100000$ and square $0<2-r^2<\sqrt2$. Both inequalities follow by integer arithmetic.

For any three of these directions, their tetrahedron with the origin is contained in the sector of the unit ball over their spherical triangle. This uses convexity of the ball and the positive cone over the spherical triangle. The sector has volume one third of the triangle's area, hence at most $A/3$. The tetrahedron has volume $|\det(u_i,u_j,u_k)|/6$, giving the determinant bound.

Let $M$ be the largest cross-product norm among the eight directions. If $M\ge1/12$, take $v$ to be the unit normal to a pair attaining $M$. Its dot product in absolute value with any other direction is below $(1/150)/M\le 12/150<1/12$. If $M<1/12$, choose any unit $v$ perpendicular to the first direction. Then $|v\cdot u_i|\le |u_1\times u_i|\le M$ for every $i$. The band has angular half-width $\arcsin(1/12)<5^\circ$.

The determinant and band bounds are invariant under individual direction reversals. They apply to each homogeneous octuple in a candidate and leave the ninth direction unrestricted. In particular they constrain the four outstanding labels 165, 717, 972 and 1023 at the explicit threshold $153/200$. The [compactness argument](uniform-gap.md) gives a strict, unquantified clearance gap below $d_*$ for the same labels.
