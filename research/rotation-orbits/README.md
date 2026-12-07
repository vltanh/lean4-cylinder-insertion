# Insertion beside a regular rotation orbit

A regular orbit of size $k$ consists of $k$ distinct lines obtained by rotating one tangent line successively through $2\pi/k$ about an axis through the sphere center. The feet may have arbitrary latitude, and their lines may have arbitrary common inclination to the meridians. The lines outside the orbit need not share this symmetry.

* Six such lines and an arbitrary seventh line have minimum clearance **strictly below $733/1000$**.
* Even if the six feet and the six oriented directions are individually displaced from such a reference orbit by Euclidean distances at most $1/2800$, the seven lines have minimum clearance **strictly below $3/4$**. The reference orbit need not itself be separated.
* A regular orbit of seven or eight and an arbitrary further line have minimum clearance **strictly below $3/4$**.
* At $3/4$, two coaxial regular orbits of sizes four and five cannot coexist. Their latitudes, bearings, and relative rotation are independent.

Thus none of the four splits of nine into two coaxial regular orbits can achieve octagonal clearance. This argument tests the rotation-orbit construction used in the [pinwheel for other ring sizes, §4](https://arxiv.org/html/2610.13972v2#S4). The unrestricted nine-line problem remains open.

## Six lines and an outsider

Write $p$ for a unit tangency foot, $v$ for a perpendicular unit direction, and $m=p\times v$. For every pair at clearance $a$ the following residuals are nonnegative:
$$
2-2p_i\cdot p_j-a^2,\qquad
Q^2-a^2(1-(v_i\cdot v_j)^2),\qquad Q=v_i\cdot m_j+v_j\cdot m_i.
$$
The first bound compares two points on the lines. For the second, $Q=(p_i-p_j)\cdot(v_i\times v_j)$. It remains a necessary inequality when directions are parallel.

Use the vertical rotation axis. Orient the vertical so the orbit feet have nonnegative height. Orient each line direction upward. Rotate around the vertical so the generator direction is $(s,0,c)$, where $c\in[0,1]$ and $s=\sqrt{1-c^2}$. Write its foot as $(-cb,B,sb)$, with $b\in[0,1]$ and $B=\sqrt{1-b^2}$. The choice $B\ge0$ uses reflection in the $xz$-plane, which only reverses the rotation indexing. When $s=0$, choose the horizontal reference angle to attain this form. Horizontal lines and vanishing coordinates are included.

Write the outsider in an azimuth frame rotated by $\lambda$. Its local direction is $(f,0,e)$ and its local foot is $(eK,g,-fK)$, with $e\in[0,1]$, $f=\sqrt{1-e^2}$, $g\in[-1,1]$, and $K=\pm\sqrt{1-g^2}$. Rotation through any multiple of $\pi/3$ fixes the reference orbit as a set. Thus $|\lambda|\le\pi/6$ suffices. Put $y=\sin\lambda\in[-1/2,1/2]$ and $x=\cos\lambda=\sqrt{1-y^2}$. These parameters also cover a vertical outsider, whose horizontal reference angle can be chosen freely together with its local foot bearing.

For consecutive orbit lines the second residual specializes to
$$
(1-c^2)\big[c^2B^2-a^2(3/4+c^2/4)\big].
$$
For each cross pair put $(u,w)=(\cos(\lambda+j\pi/3),\sin(\lambda+j\pi/3))$, $j=0,\ldots,5$. Substituting the two displayed frames gives
$$
\begin{aligned}
p_i\cdot p_j&=(Bg-cbeK)u+(cbg+BeK)w-sbfK,\\
v_i\cdot v_j&=ce+sfu,\\
Q&=(sge+fBc)u+(sK+fb)w-cgf-eBs.
\end{aligned}
$$

The [checker](check_six.cpp) bisects the five closed intervals for $(c,b,e,g,y)$ separately for the two signs of $K$. It rejects a box only if the adjacent pair's second residual or a cross pair's first or second residual is strictly below the specified lower bound throughout the box. It keeps the factor $1-c^2$ even at $c=1$. Integer arithmetic encloses every operation by multiples of $2^{-22}$ with directed rounding. Floating point only seeds an integer square-root search whose final inequalities are checked exactly. Every successful recursive split covers both closed children.

At $a=733/1000$ the lower bound for all residuals is zero. At $a=3/4$ the checker uses the weaker lower bound $-1/100$. To see why the latter also excludes perturbed orbits, compare the reference orbit with a putative packing while leaving the outsider fixed. If each foot and direction differs by at most $\epsilon$, the moment $p\times v$ changes by at most $2\epsilon$. Then $Q$ changes by at most $6\epsilon$, and $|Q|\le2$ gives a change of at most $24\epsilon$ in $Q^2$. The squared direction dot changes by at most $4\epsilon$. Since $a\le1$, the second residual changes by at most $28\epsilon$. The first changes by at most $4\epsilon$. A packing with $\epsilon\le1/2800$ would therefore satisfy all relaxed inequalities on its reference orbit, which the replay excludes.

## The longer orbits and the four-plus-five split

Write $h$ for the height of an orbit foot and $c$ for the nonnegative vertical component of a unit direction. For $c<1$ write the local foot as $(c\cos\theta,\sin\theta,-\sqrt{1-c^2}\cos\theta)$. Put $t=\pi/k$. Substitution for two neighbors under rotation by $2t$ gives their squared distance
$$
\frac{4c^2\sin^2\theta\sin^2 t}{\cos^2t+c^2\sin^2t}.
$$
For $k\ge3$ and $c<1$ the directions of these neighbors are nonparallel. If they attain clearance $a$, set $A=\sqrt{1-a^2/4}$ and $D=(a/2)\cot t$. The formula yields $\cos^2\theta\le A^2-D^2/c^2$ and hence $c\ge D/A$. Also,
$$
 h^2\le(1-c^2)(A^2-D^2/c^2)
 =A^2+D^2-A^2c^2-D^2/c^2\le(A-D)^2 .
$$
Here $D\le A$. For $c=1$ the feet have height zero, and the same bounds follow from the necessary foot chord inequality $a\le 2\sin t$.

For any two generators with heights $h_1,h_2$ and vertical components $c_1,c_2$, where $c_1+c_2>0$, take opposite line parameters $t_0=(h_2-h_1)/(c_1+c_2)$ and $-t_0$. All the rotated points so obtained have the same height $z\in[\min(h_1,h_2),\max(h_1,h_2)]$ and the same norm $\sqrt{1+t_0^2}$, since the foot is perpendicular to the unit direction. At this common latitude the two sampled horizontal polygons have the same radius $\rho$. Their differences in azimuth form a regular set of $\mathrm{lcm}(k,m)$ angles. A singleton is allowed with $m=1$. Some two sampled points, and hence their lines, are within $2\rho\sin(\pi/(2\mathrm{lcm}(k,m)))$.

For $k\ge7$ and $a=3/4$, $\cot(\pi/k)>2$. Indeed $\pi/k<22/49$ and $\tan u\le u/(1-u^2/2)<1/2$ at that upper endpoint. Thus $c>3/4$ and $|h|<1/4$. On the generator the horizontal radius at height $z$ is the norm of a vector affine in $z$, so its maximum over $[-1,1]$ is attained at an endpoint. At $z=\pm1$ this radius is $|\pm1-h|/c$. Therefore $\rho\le(1+|h|)/c<5/3$ at the common latitude with any outsider. Their closest sampled points have distance less than $(5/3)(\pi/k)<(5/3)(22/49)<3/4$.

For $k=4,m=5$, both vertical components exceed $3/8$ since $\cot(\pi/k)\ge1$ and $A<1$. Thus $|t_0|<8/3$, $\rho\le\sqrt{1+t_0^2}<3$, and the cross distance is at most $2\rho\sin(\pi/40)<3\pi/20<3/4$.

## Replay

Run from the repository root.

```sh
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all research/rotation-orbits/check_six.cpp -o /tmp/cylinder-six-orbit
/tmp/cylinder-six-orbit
```

The exact-orbit run excludes 4,358,482 boxes or their descendants (maximum depth 55). The perturbation run excludes 4,278,446 (maximum depth 45).
