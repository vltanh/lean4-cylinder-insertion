# One path covers all foot pairs within chord 0.766

**Theorem.** For nine lines tangent to the unit sphere with pairwise line distance at least $a=7653/10000$, join two feet when their chord has length at most $r=383/500$. The resulting graph is a union of paths and isolated vertices. Consequently the feet can be labeled $1,\ldots,9$ so that **all 28 nonconsecutive pairs have chord strictly greater than $0.766$**. Since $a<\sqrt{2-\sqrt2}<r$, this applies at the exact eight-ring threshold. It allows parallel axes and equality. Run `python3 near_path.py` to check the numerical comparisons using fractions.

## At most two neighbors

Let $p,q$ be short neighbors with chord length $l$. Its central angle $s$ satisfies $a\le l\le r$, $s<4/5$ in radians, and $\sin s=l\sqrt{1-l^2/4}>7/10$. The upper angular bound follows from $\sin(2/5)\ge2/5-(2/5)^3/6>r/2$. Write $q=c p+b v$ with $c=1-l^2/2$, $b=\sin s$, and $v$ the outgoing unit tangent bearing. The distance from $q$ to the axis at $p$, with unit direction $u$, is at least $a$. Hence
$$
 |u\cdot v|^2\le (l^2-a^2)/b^2 <1/400 .
$$
The last inequality uses that $l^2(1-l^2/4)$ increases on this range. Thus $v$ lies in one of the two opposite cones of half-angle $\beta=\arcsin(1/20)$ about the perpendiculars to $u$ in the tangent plane.

Two neighbors of the same foot cannot lie in the same cone. For such neighbors the difference of their $c$'s is less than $1/1000$, their $b$'s differ by less than $2/1000$ by $b^2=1-c^2$, and their bearings differ by at most $2\sin\beta=1/10$ in norm. Their own chord would be less than $a$. Therefore the degree is at most two. At a vertex of any oriented cycle the incoming **forward** tangent and the outgoing forward tangent are in the same cone.

## The oriented edge normals of a cycle are nearly parallel

Suppose a simple cycle has $k$ edges, $3\le k\le9$. Orient it consistently. For edge $i$ let $n_i$ be its unit pole, the normalized cross product of its initial and final feet. At a shared vertex $p$ both poles are $p$ crossed with the corresponding forward tangents. The preceding cone argument gives $\|n_i-n_{i+1}\|\le1/10$ with these actual signs.

Write $m=k^{-1}\sum_i n_i$. For each $i$,
$$
 \|n_i-m\|\le (10k)^{-1}\sum_j \operatorname{dist}_{C_k}(i,j)\le 2/9 .
$$
The mean cyclic graph distance is at most $20/9$ for $k\le9$, and is exactly two for $k=8$. Thus $m\ne0$. Take $N=m/\|m\|$. Each $n_i\cdot N>0$ and $\sin\angle(n_i,N)\le\|n_i-m\|$, since the distance to the line spanned by $m$ is at most the distance to $m$. In particular $n_i\cdot N>97/100$. On an eight-cycle the stronger sine bound is $1/5$.

## Winding leaves only the eight-cycle

Project each minor great-circle arc to equatorial azimuth about $N$. On an arc $\gamma(s)$ parametrized by spherical arclength with pole $n$, the lifted azimuth satisfies
$$
 \phi'(s)=\frac{N\cdot n}{1-(N\cdot\gamma(s))^2}.
$$
Indeed the numerator is $N\cdot(\gamma\times\gamma')$. The denominator is positive because $|N\cdot\gamma|\le\sqrt{1-(N\cdot n)^2}$. Consequently $97/100<\phi'<100/97$. The azimuth of a closed cycle increases by a positive multiple of $2\pi$. For $k\le7$ its increase is less than $7(4/5)(100/97)<2\pi$. For $k=9$ the increase lies strictly between $9a(97/100)>2\pi$ and $9(4/5)(100/97)<4\pi$. Both cases are impossible. An eight-cycle would wind once, with consecutive azimuth gaps less than $(4/5)(100/97)$.

## An eighth near-ring axis leaves no room for the ninth

Use the plane perpendicular to $N$ as the horizontal plane. Each foot $p_i$ of the eight-cycle has height $|h_i|\le1/5$. Its horizontal radius differs from one by at most $1-\sqrt{1-1/25}<21/1000$. Its axis direction is within projective angle $\beta$ of either incident edge pole, by the first projection bound. Its tilt from vertical is at most $\arcsin(1/5)+\beta$, with tangent less than $13/50$.

Every candidate ninth tangent line $p+t u$ meets the circular cylinder of horizontal radius one at a point of height $|z|\le1$. Write $p_z=N\cdot p$ and $u_z=N\cdot u$. Choose $\sigma\in\{-1,1\}$ with $|\sigma-u_z|\ge1$ and set $t=p_z/(\sigma-u_z)$. The resulting height is $z=\sigma t$, with $|t|\le1$. Tangency gives $\|p+t u\|^2=1+t^2$, so its horizontal radius is one.

Choose the ring foot closest in azimuth to this point. The distance of their *unit equatorial directions* is at most half the largest angle gap. Compare the actual two lines at height $z$. The point on the ring line is horizontally displaced from its foot by at most $(1+1/5)(13/50)$. Their distance is therefore at most
$$
 \frac{4/5}{2(97/100)}+\frac{21}{1000}+\frac65\frac{13}{50}<a .
$$
This rules out the eight-cycle. Ordering the remaining path components consecutively proves the theorem.

## Use in a solver

Retain all 36 original line-clearance constraints. Impose $\|p_i-p_j\|^2\ge(383/500)^2$ for $j>i+1$. The theorem shows this preserves feasibility up to relabeling, even after relaxing the new strict inequalities to weak ones. Consecutive pairs may themselves have long chords. This ordering has a small clearance gain on 28 pairs. The seven larger-distance templates impose substantially wider separations on fewer specified pairs. Combining two independently chosen labelings requires covering their relative permutations.
