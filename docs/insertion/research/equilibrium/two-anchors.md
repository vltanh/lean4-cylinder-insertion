# No positive support carried by two anchors and their common neighbors

Let $R$ be the minimum separation of a putative maximizing nine-axis configuration with distinct axial directions, at or above the eight-ring value. Then $2\sin(\pi/8)\le R<2\sin(\pi/7)<1$. Suppose a positive equilibrium is supported on $K_{2,m}$, with or without its anchor edge $AB$, with $m\ge3$. The other vertices are adjacent precisely to $A,B$ in this support. They are called neighbors below. Distances of pairs outside the support are still at least $R$.

Write $p_i$ for unit feet and $f_i p_i$ for radial reaction vectors. The [affine work identity](../../classification/contact_graphs/affine_equilibrium.md) gives
$$
\sum_i f_i p_i=0,\qquad Q=\sum_i f_i p_i p_i^T=R\sum_e\lambda_e n_e n_e^T,
$$
where $\lambda_e>0$ and $n_e$ is a common unit normal.

At most one neighbor has direction coplanar with the two anchor directions. Rotate their direction plane to horizontal. Such a neighbor is at distance $R$ from both anchors, so its height bisects their two distinct heights. Two such neighbors would have equal heights and distinct directions and therefore intersect. At a coplanar neighbor the normals are vertical, while its foot lies at a height strictly between $-1$ and $1$. Its radial reaction is zero.

At every other neighbor $i$ the two common normals are independent. The torque equations then put both closest points on its own line at $p_i$. In particular $p_i$ belongs to both solid radius-$R$ tubes about the two anchor axes. The vector $f_i p_i$ is a positive combination of outward support normals of their intersection at $p_i$. There are at least two such neighbors. Evaluate this support inequality at a second distinct neighbor foot $p_j$. It gives $f_i(p_i\cdot p_j-1)\le0$, so $f_i\ge0$. The two independent normals ensure $f_i\ne0$. For the same reason, $Q$ is positive definite. Indeed the two normals at each turning neighbor span its axial perpendicular plane, and two different axial directions give different planes.

For either anchor $D\in\{A,B\}$ and any turning neighbor the exact distance-to-line identity gives
$$
0< (1-R^2)/2\ \le c_{iD}:=p_i\cdot p_D
=1-\tfrac12(R^2+(p_i\cdot u_D)^2)\le 1-R^2/2.
$$
Thus all feet with possibly nonzero reactions are in the open hemisphere centered at $p_A+p_B$. The anchors cannot be antipodal because a turning neighbor is acute to both. Force balance implies that at least one anchor reaction is negative.

Suppose $f_A=-a<0$ and $f_B\ge0$. Dot the force balance with $p_B$. Its positive neighbor contribution implies $p_A\cdot p_B>0$. Every positive foot is acute to $p_A$. Subtract the force identity evaluated at $p_A$ from $p_A^T Qp_A$. The $A$ term cancels and every positive term is strictly negative, since all feet are distinct. This contradicts $Q\succ0$. Relabeling handles the case of a sole negative reaction at $B$.

It remains to allow $f_A=-a<0$ and $f_B=-b<0$. Set $t=p_A\cdot p_B$. The same subtraction and positive definiteness imply
$$
\sum_{i\text{ neighbor}} f_i c_{iA}(1-c_{iA})< b t(1-t).
$$
This already forces $t>0$. The upper bound on $c_{iA}$ gives a lower bound of $(R^2/2)\sum_i f_i c_{iA}=(R^2/2)(a+bt)$ on the left. Evaluating also at $B$ and adding yields
$$
 R^2/2 < \frac{t(1-t)}{1+t}\le 3-2\sqrt2.
$$
The upper bound follows from $(t-(\sqrt2-1))^2\ge0$. But $R^2/2\ge 1-\sqrt2/2>3-2\sqrt2$. This excludes every $m\ge3$.

In a two-connected positive support, no two degree-two vertices are adjacent. If there were exactly two vertices of degree at least three, every other vertex would be a common degree-two neighbor of those two. The case $m=2$ is the four-vertex diamond or a cycle, already excluded. The two-anchor argument therefore forces at least three vertices of degree at least three, independently of the number of zero-weight contacts.
