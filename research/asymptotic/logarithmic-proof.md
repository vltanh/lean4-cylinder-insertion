# An independent logarithmic bound from a triangle-free graph

Write $M(d)$ for the largest size of a set of tangent lines to the unit sphere with pairwise distance at least $d$. We prove
$$
M(d)\gg d^{-1}\log(1/d).
$$
All the lines can lie in any prescribed open neighborhood of a given tangent line. Constants can depend on the neighborhood. The proof uses a two-dimensional family and gives explicit estimates for its edge and triangle probabilities.

## A local model

For small $b=(x,y)$, let
$$
z=\sqrt{1-x^2-y^2},\quad p=(x,y,z),\quad
f=x+y,\quad g=-(x+yf)/z,\quad V=(1,f,g).
$$
The line $L_b=p+\mathbb RV$ is tangent since $p\cdot V=0$. The derivative of $(f,g)$ at zero has rows $(1,1),(-1,0)$. Hence different parameters in a sufficiently small disk have nonparallel directions. Rotation carries $L_0$ to any specified tangent line.

For two parameters set
$$
F(b,b')=(p(b')-p(b))\cdot(V(b)\times V(b')).
$$
The line distance is $|F|/|V(b)\times V(b')|$. On a fixed larger disk the cross product is $O(|b-b'|)$. Both first partial gradients of $F$ vanish on the diagonal and are $O(|b-b'|)$ thereabouts.

Split offsets into two charts
$$
q_1=b+(s,su),\qquad q_2=b+(su,s),\qquad |u|\le1 .
$$
Their area Jacobians are $|s|$. Analyticity and the double zero of $F$ on the diagonal extend $G_i=F(b,q_i)/s^2$ analytically across $s=0$. At $b=0$, the quadratic term of $F(0,(x,y))=-yg+(z-1)f$ is $xy$. Thus $G_i(0,0,u)=u$. By compactness in $u$ and the implicit function theorem, each chart has a unique analytic root $u_i(b,s)$ near zero, and $\partial_u G_i\ge1/2$ throughout the charts for sufficiently small $b,s$. Work on a sampling disk so small that all snap-to-root parameters belong to the larger disk. Write $Q_i(b,s)$ for the exact root offset point in chart $i$.

If $L_b,L_{q_i}$ are closer than $d$, then $|G_i|\ll d/|s|$. Consequently the allowed $u$-interval has length $O(\min(1,d/|s|))$ and $|q_i-Q_i(b,s)|\ll d$. Integration against $|s|\,ds\,du$ gives $O(d)$ for the probability of an edge, uniformly in its fixed first endpoint.

## Triples

Set $H_{ij}(b,s,t)=F(Q_i(b,s),Q_j(b,t))$. On a fixed sufficiently small neighborhood,
$$
 |H_{ii}|\asymp |st(s-t)^2|,\qquad |H_{12}|\asymp |st|.
$$
Here are the factorization and the nonzero coefficients. Both functions vanish on $s=0$ and on $t=0$ since the branches give actual intersections with $L_b$. Analyticity therefore gives a factor $st$. For $i=j$, the function and its first normal derivative vanish on $s=t$ by the double diagonal zero of $F$. The quotient by $st$ retains those two zeros on the punctured diagonal, hence on its closure, and it has a further analytic factor $(s-t)^2$.

To evaluate the remaining factors at the origin use the equation
$$
(1+z)xy+f(y^2-zx^2)=0
$$
for intersection with $L_0$, obtained by multiplying $-yg+(z-1)f=0$ by $z(1+z)$. On each branch let $X=x-y/f$ be the intersection coordinate on $L_0$ for nonzero parameter. Substituting into the equation gives

| Branch | Foot coordinates $(x,y)$ | $(f,g)$ | $X$ |
| --- | --- | --- | --- |
| 1 | $(s,s^2/2+O(s^3))$ | $s(1+s/2+O(s^2),-1+O(s^2))$ | $s/2+O(s^2)$ |
| 2 | $(-s^2/2+O(s^3),s)$ | $s(1-s/2+O(s^2),-s/2+O(s^2))$ | $-1-s/2+O(s^2)$ |

At $b=0$, moving both determinant base points to their intersections with $L_0$ gives exactly
$$
 H_{ij}=(X_j(t)-X_i(s))(f_i(s)g_j(t)-g_i(s)f_j(t)).
$$
On the two same-branch diagonals the leading homogeneous term is $st(t-s)^2/4$. For the mixed pair it is $-st$. Continuity of the analytic quotients proves the asserted uniform bounds.

For a triangle with common first vertex $b$, snap the two remaining parameters to $Q_i,Q_j$ as above. The third edge and the gradient estimate give
$$
 |H_{ij}|\ll d(|Q_i-Q_j|+d).
$$
Indeed the two displacements are $O(d)$, while the gradient along the intervening segment is $O(|Q_i-Q_j|+d)$.

On one branch $|Q_i(b,s)-Q_i(b,t)|\ll |s-t|$. Either $|s-t|\le d$ or $|st(s-t)|\ll d$. The first region has area $O(d)$ in the fixed $(s,t)$ square and the second has area $O(d^{2/3})$. For the latter, polar integration bounds the area by a constant times
$$
 d^{2/3}\int_0^{2\pi}
 |\cos\theta\sin\theta(\cos\theta-\sin\theta)|^{-2/3}\,d\theta .
$$
The angular factors have simple, distinct zeros, so the integral converges. For mixed branches $|st|\ll d(|s|+|t|+d)$, hence $\min(|s|,|t|)\ll d$, a region of area $O(d)$. For each allowed $(s,t)$, the angular restrictions multiplied by their two Jacobians give $O(d^2)$. Sampling three independent uniform points from the disk therefore gives triangle probability $O(d^{8/3})$.

## Extracting the packing

Take $m=\lceil d^{-5/4}\rceil$ independent samples and join pairs at distance less than $d$. Their expected edge count is $O(m^2d)$ and their expected triangle count is $O(m^3d^{8/3})=o(m)$. Markov's inequality gives a realization with $O(m^2d)$ edges and at most $m/4$ triangles. Delete one vertex from each triangle still present. Delete also the vertices whose original degree exceeds a sufficiently large constant times $md$. Their number is at most $m/4$ by the edge bound. The remaining triangle-free graph has at least $m/2$ vertices and maximum degree at most $D=O(md)$, where we can choose $D\asymp d^{-1/4}$.

The triangle-free independence theorem supplies an independent set of size $\gg m\log D/D\gg d^{-1}\log(1/d)$. This gives the desired axis packing. Dilating the axes by $2/(2-d)$ and thickening them to radius $d/(2-d)$ gives congruent cylinders tangent to the unit ball. Taking $d=a\log n/n$ for a sufficiently small absolute $a>0$ proves $R_n\gg \log n/n$. [N. Alon, *Independence numbers of triangle-free graphs*, Proposition 1](https://www.cs.tau.ac.il/~nogaa/PDFS/indaks.pdf)
