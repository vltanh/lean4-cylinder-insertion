# Short edges between tangency feet

Consider any packing of tangent lines at clearance at least $3/4$. Write $p_i$ for the point where line $i$ touches the unit sphere. Join two feet by a short edge if their chord has length at most one, equivalently $p_i\cdot p_j\ge1/2$.

**The short-edge graph is planar and triangle-free, with maximum degree four.** For nine feet, at most fourteen of the 36 pairs are short. Every spherical cap of angular radius $30^\circ$ contains at most two feet.

## The graph lies on the convex hull

Every foot pair has distance at least $3/4$, so $p_i\cdot p_j\le h=23/32$ for distinct labels. For a short edge $ij$, the functional with normal $p_i+p_j$ takes the value $1+p_i\cdot p_j\ge3/2$ at its endpoints. At every other foot it takes value at most $2h=23/16<3/2$. Thus the segment is an exposed hull edge. In particular it belongs to every triangulation of the hull boundary. This also gives a plane embedding when the feet lie in a plane.

## Endpoint signs on short edges

Put $c=p_i\cdot p_j$ on a short edge. At $p_i$, measure the bearing $\alpha_i$ of the line direction in the oriented tangent frame with first axis pointing along the great circle toward $p_j$. Parallel transport this frame to $p_j$ and define $\alpha_j$ there. Using the return bearing at $p_j$ reverses both tangent-frame axes, preserving the bearing modulo $\pi$. Thus both definitions give the same slope $t_j=\tan\alpha_j$.

When both slopes are finite the squared line distance equals

$$
\frac{(1-c)^2(t_i+t_j)^2}{1-c^2+t_i^2+t_j^2-2c t_i t_j}.
$$

To verify the identity, set $p_i=(0,0,1)$, $p_j=(s,0,c)$, $s=\sqrt{1-c^2}$. The two unnormalized directions are $(1,t_i,0)$ and $(c,t_j,-s)$. If $t_i t_j\le0$, the denominator exceeds $(t_i+t_j)^2$. This would give distance at most $1-c\le1/2$. Consequently finite slopes on a short edge have the same nonzero sign. If just one slope is infinite, direct substitution of $(0,1,0)$ for that direction also gives distance $1-c$. The remaining possibility is a short edge with both endpoint directions perpendicular to its great circle.

At either foot the distance from the other foot to the line is at least $3/4$. Orthogonal projection therefore gives

$$
\cos^2\alpha_i\le
\frac{2-2c-9/16}{1-c^2}
=\frac{2}{1+c}-\frac{9}{16(1-c^2)}
\le \frac7{12}.
$$

The last expression before the inequality decreases on $[1/2,h]$. All eligible line directions lie within the projective angular distance $w=\arcsin\sqrt{7/12}$ of the perpendicular bearing. The positive-slope and negative-slope portions of this interval each have width $w$.

## Angles at a short triangle

For any two short neighbors $j,k$ of $i$, let $A\in[0,\pi]$ be the angle between the two great-circle bearings pointing away from $i$. Take $x=p_j\cdot p_k$, $y=p_i\cdot p_j$ and $z=p_i\cdot p_k$. The spherical cosine law gives

$$
\cos A=\frac{x-yz}{\sqrt{(1-y^2)(1-z^2)}}.
$$

Here $x\le h$ and $1/2\le y,z\le h$. To maximize the right side, set $x=h$. Its derivative in $y$ has the sign of $hy-z$, so its maximum over the interval occurs at an endpoint. The same argument applies to $z$. At the four resulting corners the possible values are $5/8$, $23/\sqrt{1485}$ and $23/55$. All are at most $5/8$. Hence for any two short neighbors, $A\ge\arccos(5/8)>w$, where the strict comparison follows from $1-(5/8)^2=39/64>7/12$.

If all three edges are short, then also $x\ge1/2$ and
$\cos A\ge(1/2-h^2)/(1-h^2)=-17/495$. Consequently $|\cos A|\le5/8$: the bearing separation is greater than $w$ even modulo $\pi$. At this vertex a perpendicular bearing on either edge would put its neighbor's bearing within $w$, which is impossible. Equal slope signs on both incident edges would place their bearings in the same interval of width $w$, also impossible. The two signs must therefore be opposite at each vertex of the triangle. Since an edge has the same sign at its two ends, this would alternate two signs around an odd cycle. This proves triangle-freeness, including all perpendicular cases and equality at unit chord length.

## Degrees and pair counts

At each vertex the actual great-circle bearings to the short neighbors lie in two opposite intervals of width $2w$, centered at the two perpendiculars to its (unoriented) line. Three bearings in one interval would include a consecutive pair at distance at most $w$. The preceding lower bound on $A$ precludes this. Each interval thus contains at most two bearings. In fact two short neighbors now satisfy $x<1/2$ by triangle-freeness, and the same cosine law gives $A>\arccos(1/3)$.

The planar triangle-free edge bound $e\le2v-4$ gives $e\le14$ for nine vertices. The chord between any two points of a spherical cap of angular radius $30^\circ$ is at most one, proving the cap assertion.
