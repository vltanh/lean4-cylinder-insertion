# A parallel pair straddles at most five outsiders

Let the pairwise distance of sphere-tangent lines be at least $d_0=7653/10000$. A parallel pair straddles at most five other lines. In a nine-line packing, at least two of the seven other lines must therefore be outside the projected interval whenever all seven have a direction different from the pair. The bound allows parallel directions among the outsiders.

## Coordinates and cover

The [three-per-branch theorem](README.md#three-per-branch) shows that six straddled outsiders must occupy three positions on each meridional branch. It also gives a pivot half-width $63.25^\circ\le h\le90^\circ$. Use the closed cover $[63^\circ,64^\circ],\ldots,[89^\circ,90^\circ]$. For each outsider let $a$ be its outward bearing, $b$ its oriented inclination and $f$ its phase, in the coordinates

$$
 n=(\cos a,\sin a,0),\quad v=(\sin a,-\cos a,0),\quad
 u=\sin b\,v+\cos b\,z,\quad p=\sin f\,n+s\cos f\,(n\times u).
$$

Here $s\in\{-1,1\}$ is the branch. The cover uses $|a|\le41^\circ$, $0\le b\le180^\circ$, $|f|\le14^\circ$. The two signed clearances against the pivot require

$$
 d_0-\sin(h-a)\le\sin f\le\sin(h+a)-d_0 .
$$

The [driver](check_six.py) encloses these conditions with the rational eighth-degree strips of the three-per-branch proof. Within each wider bearing bin it pools the phase ranges over all its strips and half-width subintervals. The two branches use the same initial boxes.

## A product formula for pair clearance

For outsiders $i,j$ put $A=(a_j-a_i)/2$, $B=(b_i+b_j)/2$, $C=(b_i-b_j)/2$, and define two complex numbers

$$
 z_1=\cos C\cos A+\mathrm{i}\cos B\sin A,\qquad
 z_2=\sin B\sin A+\mathrm{i}\sin C\cos A .
$$

Set $F=(-s_i f_i+s_j f_j)/2$ and $G=(-s_i f_i-s_j f_j)/2$. Let $H(t)=\sin t$ when $s_i=s_j$, and $H(t)=\cos t$ otherwise. For nonparallel directions the pair distance is exactly

$$
 2\,|H(\arg z_1+F) H(\arg z_2+G)|.
$$

To verify this, write $T=a_j-a_i$, $g=\sin(b_j-b_i)-\cos b_i\sin b_j(1-\cos T)$ and $k=-\sin(b_j-b_i)-\cos b_j\sin b_i(1-\cos T)$. Expanding the signed numerator gives

$$
 W=(p_i-p_j)\cdot(u_i\times u_j)
 =g\sin f_i+k\sin f_j+\sin T(s_j\cos f_j\sin b_i-s_i\cos f_i\sin b_j).
$$

The real parts of $2z_1\overline{z_2}$ and $2z_1z_2$ are $\sin T\sin b_i$ and $\sin T\sin b_j$ respectively. Their imaginary parts are $-k$ and $-g$. The sine and cosine product identities, using $F-G=s_j f_j$ and $F+G=-s_i f_i$, now give

$$
 W=4s_j |z_1z_2|H(\arg z_1+F)H(\arg z_2+G).
$$

The squared norms of $z_1,z_2$ are $(1+u_i\cdot u_j)/2$ and $(1-u_i\cdot u_j)/2$. Thus $2|z_1z_2|=\|u_i\times u_j\|$. Equal outsider directions have $a_i=a_j$, $b_i=b_j$ in the open polar chart, and $z_1=1$. Their actual foot chord is $2|H(F)|$. Opposite outsider directions cannot both have outward bearings in this chart. These facts justify bounding a factor by one whenever its rectangle can contain zero, including a genuinely parallel pair.

The [checker](six_outsiders.cpp) bounds the real and imaginary parts of each $z$ with fixed-point interval arithmetic. For a rectangle excluding zero, it proposes an angular sector of width less than $180^\circ$. Exact directed cross-product inequalities at all four corners certify both supporting rays. Those inequalities hold throughout the rectangle by convexity. If any check fails it uses one as the upper bound. This construction provides separate upper bounds for both factors even when the two outsider directions approach each other.

## Further pair tests

The direct cross-product expansion also gives

$$
 \|u_i\times u_j\|^2=g^2+\sin^2 T\sin^2 b_j=k^2+\sin^2 T\sin^2 b_i .
$$

The checker compares a lower bound from these two forms and $1-(u_i\cdot u_j)^2$ against upper bounds on $W^2$. Two equivalent forms of $W$ reduce interval cancellation. It bounds the foot chord separately by expanding $p_i\cdot p_j$. For same-branch pairs it can first apply the [signed meridional turn inequality](signed_turn_bounds.md) alone.

For any proposed rational $t$, the point $p+t u$ lies on its line. A change in $a$ or $b$ rotates the frame and moves this point by at most $\sqrt{1+t^2}$ times the angle change in radians. A change in $f$ moves it by at most the angle change. The checker uses these bounds from the box centers for both the feet and a proposed pair of nearby points. Only strict fixed-point comparisons can reject a pair. All rejection thresholds use a downward rounding of $d_0$.

## Enumeration and replay

The two branch graphs record possible same-branch pairs. Each initial box has bearing width plus phase width below $44^\circ$, so the three-per-branch transport argument excludes two members of the same branch in one box. A third graph records possible pairs of opposite branches, including when both use the same box. For each positive triangle the checker intersects its three neighbor sets and enumerates every negative triangle in the intersection. This exhausts every possible assignment of the six outsiders.

For each remaining sextet, bisect a box along a widest coordinate. The two closed children share their splitting boundary. A child can be discarded only when the pivot inequality fails or the child conflicts with another member of the sextet. A forced child replaces its parent immediately. When both survive, both combinations must be excluded. Reaching the resolution limit with an unresolved sextet fails the replay.

Run from the repository root with Python assertions enabled and a C++17 compiler.

```sh
python3 research/straddled-outsiders/check_six.py --workers 2
```
