# The eight-axis negative triangle excludes a projective direction cap

Consider eight skew tangent axes with clearance at least $7653/10000$. Suppose there is a labeling and orientation in which every increasing direction triple has positive determinant and the only negative Plücker pair signs are the three pairs within the last three labels. **No projective cap of slope $1/29$ contains the eight directions.** Equivalently, for every unit $z$ at least one unoriented direction makes an acute angle greater than $\arctan(1/29)$ to the line through $z$. This applies to each of the six deletions of an unmarked axis from class 874 with determinant word zero, independently of any ninth axis.

## Projection to a regular octagon

Suppose every axis direction fits in such a cap. Switch the required orientations to bring them all near $z$; encode these switches by $t_i\in\{-1,1\}$. The switched pair sign is $s_{ij}=t_it_j e_{ij}$ for the original sign $e_{ij}$. Its increasing triple signs are $t_it_jt_k$. The [horizontal projection argument](negative_triangle_cap.md) applies to these switched directions with $s=1/29$. It gives planar slopes $v_i$, unit horizontal feet $p_i$, and the conditions
\[
 s_{ij} J(p_j-p_i)\cdot\frac{v_j-v_i}{\|v_j-v_i\|}\ge\delta,
 \qquad \delta=7653/10000-4/29^2.
\]
The projected slope triples have the switched signs, since the switched directions are positive multiples of $(v_i,1)$.

Every horizontal foot gap exceeds $44.7^\circ$. Its deviation from a regular $45^\circ$ gap therefore exceeds $-0.3^\circ$. The deviations sum to zero. Any run of at most seven gaps differs from its regular length by at most $2.1^\circ$ in either direction. Rotate the horizontal plane to set the first foot azimuth at zero. Let $r_i\in\{0,\ldots,7\}$ be the cyclic position of foot $i$ and $k=(r_j-r_i)\bmod 8$ for $i<j$. The nominal azimuth of the signed ray $s_{ij}J(p_j-p_i)$ is
\[
 C_{ij}=180^\circ+22.5^\circ(2r_i+k)+180^\circ [s_{ij}<0]\pmod{360^\circ}.
\]
Indeed an oriented chord has the mean of its two lifted endpoint azimuths plus $90^\circ$ as its azimuth. The error in this nominal signed normal is at most $2.1^\circ$.

Put $m=\min(k,8-k)$. The actual chord length is bounded above by $L_m=2\sin(\min(180^\circ,45^\circ m+2.1^\circ)/2)$. The slope bearing $b_{ij}=\arg(v_j-v_i)$ lies in the closed arc of radius $A_m$ about $C_{ij}$, where
\[
 (A_1,A_2,A_3,A_4)=(20^\circ,61^\circ,68^\circ,70^\circ).
\]
The exact [angle checks](check_negative_triangle_cap.py) prove $2\sin(44.7^\circ/2)<\delta$ and $L_m\cos(A_m-2.1^\circ)<\delta$ for every $m$.

## Checking all orientations and cyclic placements

Store one lifted bearing for every ordered-from-smaller-label edge, using an initial interval $[C_{ij}-A_m,C_{ij}+A_m]$ about the representative $0\le C_{ij}<360^\circ$. The reverse ray adds $180^\circ$. For every triple $i<j<k$ the actual planar determinant sign is known. If positive, at each of $i,j,k$ the directed angle from the next to the third cyclic vertex belongs to $(0,180^\circ)$ modulo $360^\circ$. A negative sign reverses these two rays. These are necessary conditions on the same 28 real bearings.

For two lifted bearings $x,y$ this gives $y-x+c$ in the union of the closed intervals $[360^\circ h,360^\circ h+180^\circ]$, with the known reverse-ray offset $c$. Intersect its computed bounds with that union and keep the hull $[L,U]$. The difference constraint $L\le y-x+c\le U$ then tightens both bearing intervals. An empty intersection rules out the assignment. The five integers $-2\le h\le2$ cover the possible values because the initial absolute bearing intervals are contained in $[-70^\circ,430^\circ]$ and $|c|\le180^\circ$. The [integer checker](check_projective_cap.cpp) repeats these operations on half-degree endpoints until a contradiction or a fixed point.

It excludes all $256\times7!=1{,}290{,}240$ choices of the orientation switches and cyclic foot placements. The three-determinant constraints include both orientations. As a positive control the actual foot placement from the [one-negative-edge limiting family](check_one_defect_limit.py) survives exactly the same test with its one edge marked negative.

From this directory run

```sh
python3 check_negative_triangle_cap.py
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_projective_cap.cpp -o /tmp/cylinder-874-direction-cap
/tmp/cylinder-874-direction-cap
```
