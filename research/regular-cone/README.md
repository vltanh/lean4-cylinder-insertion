# Nine nearly regular directions on a circular cone

Let $s=\sqrt{1-c^2}$, $0\le c\le 1$, and $v_i=(s\cos\phi_i,s\sin\phi_i,c)$. Suppose that after a rotation and cyclic labeling each $\phi_i$ differs from $40^\circ i$ by at most $2^\circ$. For any nine lines tangent to the unit sphere with these directions, the minimum distance is **strictly below $3/4$**, for every choice of the nine tangency feet and crossing signs. At exactly regular azimuths it is strictly below $93/125$.

More generally the octagonal clearance is impossible if each oriented direction $u_i$ satisfies $\|u_i-v_i\|\le s/3000$ independently. This covers a family of directions within the sign catalogue. It does not exhaust any primary label.

## Pair formula

Write $m_i=p_i\times v_i$ for the moment of the tangent line with unit foot $p_i$. In the tangent basis $(-\sin\phi_i,\cos\phi_i,0),(-c\cos\phi_i,-c\sin\phi_i,s)$ put $m_i=(\cos\beta_i,\sin\beta_i)$. For a pair of nonparallel axes the distance is the absolute value of the sum of their moments dotted with the normalized projections of the other direction. Put $r=(j-i)\bmod 9$, and let $t$ be the half azimuth difference reflected into the first quadrant. Then $|t-20^\circ\min(r,9-r)|\le 2^\circ$. Put $\sigma=1$ for $r\le4$ and $\sigma=-1$ otherwise. The two projections have coordinates $(\sigma a,b)$ and $(-\sigma a,b)$, where
\[
(a,b)=\frac{(1,c\tan t)}{\sqrt{1+c^2\tan^2 t}}.
\]
Their dot products give the signed distance
\[
\sigma a(\cos\beta_i-\cos\beta_j)+b(\sin\beta_i+\sin\beta_j).
\]
The [projection calculation](../skew874-subsets/regular_cone.md) gives the basis formula directly.

## Finite cover

Use closed inclination slabs $[k/128,(k+1)/128]$ and 240 equally spaced closed phase bins centered at $2\pi q/240$. At each inclination and azimuth interval the two coefficients are bounded by their extreme values at the endpoints because $z\mapsto (1,z)/\sqrt{1+z^2}$ has monotone components for $z\ge0$. Integer intervals for the phase centers give an upper bound for the absolute signed distance at the centers. Each actual moment differs from its center by a chord at most $\pi/240$. Adding $2\pi/240<44/(7\cdot240)$ thus covers both moments for the entire pair. The coefficient bounds and phase centers use outward rounding, including on bin boundaries.

Build a graph between the phase bins of distinct vertices. An edge is retained if this upper bound reaches the proposed clearance. Every packing would give a nine-clique, one bin for each vertex. The depth-first search tries every bin of a remaining vertex after intersecting its domain with all assigned pair constraints. For the outer loop, take a bin with least index modulo 120, cyclically shift its vertex to zero, and negate every moment if needed to put that bin in the lower half. Both symmetries preserve absolute clearance and the allowed perturbations of the azimuths.

At zero azimuth error all 128 slabs are excluded at $93/125$ in 2,504,489 search nodes. At two degrees the first 118 slabs are excluded at $3/4$ in 4,526,133 nodes. For $c\ge118/128$ the section points of the nine lines in the equatorial plane have radii in $[1,1/c]$, by tangency. Two have azimuth gap at most $40^\circ$. For radii $x,y$ in that interval the squared chord is at most $x^2+y^2-2xy\cos40^\circ$. This bound increases in each radius since $x/y\ge118/128>\cos40^\circ$. Its maximum chord is $2\sin20^\circ/c<3/4$, using $\sin20^\circ<343/1000$. Line distance is at most the distance of their section points. When $c=1$, the sharper bound is $2\sin20^\circ$.

## Perturbing the directions

For $s>0$ the cross-product norm of every reference pair is at least $s|\sin(\phi_j-\phi_i)|\ge s\sin16^\circ>s/4$, by projection on the horizontal azimuthal basis. A chord perturbation of each direction by at most $\eta=s/3000$ changes the pair cross product by at most $2\eta$. Its normalized direction therefore moves by at most $4\eta/(s/4)=16/3000$. Rotate each actual tangency foot back to a reference foot using the shortest rotation of its direction. This moves each foot by at most $\eta$. In the distance formula $|(p_i-p_j)\cdot n_{ij}|$ these changes cost at most $2\eta+32/3000$. Thus the minimum distance remains below $3/4+34/3000<7653/10000$.

From the repository root run

```sh
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all research/regular-cone/check.cpp -o /tmp/check-regular-directions
python3 research/regular-cone/constants.py 240 128 0 93/125 | /tmp/check-regular-directions
python3 research/regular-cone/constants.py 240 128 2 3/4 118 | /tmp/check-regular-directions
```
