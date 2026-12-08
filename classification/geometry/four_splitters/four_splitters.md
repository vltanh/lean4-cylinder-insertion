# At most four outsiders can split a parallel triple

Let a parallel triple have common vertical direction and tangency feet on the horizontal unit circle. At the target distance $d=2\sin(\pi/8)$, at most four external axes can isolate the same foot $P$. More precisely, on each side of the triple’s horizontal plane there are at most two such outsiders, where a side is specified by the outsider's tangency foot. The separate one-isolate argument proves that a single $P$ accounts for every outsider splitting the triple, so at least two of its six outside axes segregate.

Write $S,T$ for the other triple feet, $h$ for one half their shorter angular separation, and $n_0$ for the negative of their angular midpoint. For a splitting outsider choose the horizontal unit normal $n$ to its projected line toward $P$, and write the projected line as $n\cdot x=y$. Then $n\cdot P-y\ge d$ and $y-\max(n\cdot S,n\cdot T)\ge d$. Thus $y\le1-d$ and both $S,T$ belong to the open semicircle with negative projection on $n$. If $a$ is the azimuth of $n$ from $n_0$, the larger of their heights is $-\cos(h+|a|)$, and $h\ge\pi/8$ by their mutual clearance. With $\xi$ the azimuth of $P$, these facts imply
$$
d-\cos(\pi/8+|a|)\le y\le \cos(a-\xi)-d.
$$
The vertex $P$ is outside the shorter arc $ST$ because it is on the opposite side of a separating line. Its angular distance to each of $S,T$ is at least $2\arcsin d$ by their projected separations of at least $2d$. Hence $|\xi|\le\pi-h-2\arcsin d<11\pi/32$. Reflection in the vertical plane containing $n_0$ gives $0\le\xi\le11\pi/32$.

Let $w=z\times n$. Orient the outsider so its horizontal direction points along $w$, and write
$$
u=w\sin b+z\cos b,\qquad p=n\cos g+(w\cos b-z\sin b)\sin g .
$$
Its distinct direction from the triple gives $0<b<\pi$. The offset is $y=\cos g$. The vertical coordinate of the foot is $-\sin b\sin g$ and never vanishes in the domain below. Reflection in the horizontal plane exchanges the two sides, so to exclude three splitters on the same side it suffices to consider $0<g<\pi$. The inequalities imply that all poses belong to the following outward-rounded ranges (angles in radians):
$$
|a|\le13\pi/64,\quad 54\pi/128\le g\le72\pi/128,\quad 0\le b\le\pi .
$$
For example $\cos(21\pi/64)<2d-1$, $\cos(54\pi/128)>1-d$, $\cos(72\pi/128)<d-\cos(\pi/8)$, and $\sin(17\pi/64)<d$. These elementary comparisons follow also by the Taylor bounds used in the verifier. In the program the transverse coordinates are rotated through $\pi$, which preserves all measured distances.

## Separation tests

The graph vertices are cells of outsider poses. A cell's mask records all common $\xi$ subintervals consistent with its signed triple-height inequalities. Every cell has foot diameter below $153/200<d$, so one cannot contain two mutually separated outsiders. For two distinct cells the verifier retains an edge unless it can prove incompatibility. Every triple of admitted vertices with a common $\xi$ bit is subdivided recursively until one of its pairs is rigorously incompatible or its common domain is empty.

The first pair incompatibility predicate produces rational parameters on both lines. It bounds their point separation over each entire pair of cells by integer midpoint/radius arithmetic, or by the 64 pairs of angular corners with a second-derivative error allowance. The pure second derivatives of $p+s u$ in $a,b$ have norm at most $1+|s|$, and in $g$ at most $1$. Tensor linear interpolation therefore contributes at most $((1+|s|)(r_a^2+r_b^2)+r_g^2)/2$ on a box of angular halfwidths $r$. Mixed derivative terms need no allowance, by successive interpolation in each variable and the convexity of the interpolation weights. Centroid estimates vary $a$ first at central $b,g$, then $b,g$ at fixed azimuth. This gives the coordinate-radius bounds in the code. All candidate parameters from floating point are rounded to dyadic rationals before the integer norm check.

The signed Plücker test uses angles $a_i,g_i,b_i$, with $s_i=\sin b_i$, $c_i=\cos b_i$, $G_i=\cos g_i$, $H_i=\sin g_i$ and $\delta=a_j-a_i$. Put
$$
X=s_i c_j-c_i s_j\cos\delta,\qquad Y=s_j c_i-c_j s_i\cos\delta.
$$
Expansion of $(p_i\times u_i)\cdot u_j+(p_j\times u_j)\cdot u_i$ gives
$$
N=\sin\delta(s_i H_j-s_j H_i)+G_i X+G_j Y .
$$
Furthermore $\|u_i\times u_j\|^2=X^2+(s_j\sin\delta)^2=Y^2+(s_i\sin\delta)^2$. A pair is incompatible when an integer interval upper bound on $|N|^2$ is strictly below $(153/200)^2$ times a lower bound on the squared norm. For parallel pairs that lower bound is zero, leaving the separate point tests applicable.

When both directions are near vertical, divide $N,X,Y$ and both cross-product components by $\max(s_i,s_j)>0$. In the displayed formulas this sets the larger sine to 1 and the smaller to a ratio in $[0,1]$, while both cosines stay unchanged. The code checks both possible orders and 16 closed subintervals for the ratio, discarding a ratio subinterval only if its product with the larger sine cannot meet the smaller sine range. This controls arbitrarily small nonzero tilts without asserting that an outsider can have the same direction as the triple.

The scale is $Q=2^{26}$. Trigonometric centers use an exact rational Taylor polynomial of degree 32 with input error from replacing $\pi$ by $3.141592653589793$, then rounding toward zero. After reduction to $[-\pi,\pi]$ the total center error is below $2/Q$. Every interval product uses outward error allowances. Norm comparisons use signed 128-bit integer arithmetic. The accompanying executable returns failure on an unresolved leaf.

~~~
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined verify_four_splitters.cpp -lgmpxx -lgmp -o verify
seq 0 15 | xargs -n1 -P4 ./verify
~~~

The 16 root charts subdivide the entire isolated-foot azimuth range. The CSV gives the root pose mesh, chart index, chart count, active pose cells, edges, adaptive triangle boxes, maximum adaptive depth, and unresolved count. All unresolved counts are zero.
