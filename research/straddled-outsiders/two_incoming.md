# Determinant orders with two incoming parallel pairs

Label the parallel groups $A,B,P$ in that order and the three singleton groups $3,4,5$. In each order in the [registry](check_two_incoming.py), $A$ straddles $B$ and $P$, and $B$ straddles $P$. The clearance used for all interval exclusions is $d_0=7653/10000$. Perturbing the six directions from an octagonal packing leaves this smaller clearance valid while making all distinct-direction triples generic, as in the [primary projection argument](../../classification/geometry/three_pairs/proof.md).

Set the pivot direction to $z$ and its two feet to $(\pm\sin h,\cos h,0)$. The [two-incoming width bound](outside_occupancy.md) gives $h>80.625^\circ$. The closed bands $[80,81],\ldots,[89,90]$ cover every possible width, including the antipodal boundary. The first pivot endpoint is the positive $x$ endpoint. Its name and the choice of coorientation fix the coordinate system.

## Mixed meridional coordinates

Use $n=(\cos a,\sin a,0)$, $v=(\sin a,-\cos a,0)$, $u=\sin b\,v+\cos b\,z$, and $p=\sin f\,n+s\cos f\,(n\times u)$. An outsider straddled by $P$ has the two branches and closed intervals of the [six-outsider proof](six_outsiders.md). For each exterior direction orient $n$ toward the midpoint direction $+y$ and write $a=90^\circ+\alpha$. Let $e=1$ for a foot above both pivot projections and $e=-1$ for a foot below both. In either case one may use $s=1$ and $f=e90^\circ+\psi$, allowing both signs of $\psi$. The [exterior cap bound](outside.md) reads
$$
 \cos\psi+\cos(H+|\alpha|)\ge d_0,
 \qquad H=180^\circ-h\ (e=1),\qquad H=h\ (e=-1).
$$
The range $|\alpha|\le41^\circ$ covers all exterior bearings in these bands. On each closed bearing interval the smallest $|\alpha|$ and smallest $H$ provide an outer bound for $|\psi|$. The driver rounds this bound outward on an eighth-degree grid. Parallel endpoints admit a common representation for their shared bearing and inclination, including at a shared boundary. An incoming pair has opposite exterior signs.

## Signed distance and order tests

For positions $i,j$ the symmetric crossing quantity is $(p_i-p_j)\cdot(u_i\times u_j)$. The two expansions and the lower bounds on the cross-product norm in the [six-outsider proof](six_outsiders.md) enclose both its magnitude and its sign. Each of the two signs is retained when its signed upper bound can reach $d_0\|u_i\times u_j\|$. The chord, sampled-line-point and signed product tests apply in both coordinates. The narrower meridional-turn test is applied only when both phase intervals are within $[-14^\circ,14^\circ]$.

A straddled foot gives positive crossing with the first endpoint of $P$, and an exterior foot gives $-e$. Indeed $z\times u=\sin b\,n$ with $0<b<180^\circ$. In each of the two overall crossing signs this fixes the abstract group coorientation from its canonical first endpoint. The two feet of an incoming pair use this same coorientation. The checker tries both assignments of its positive and negative feet to the abstract endpoints. It also tries both global determinant senses. The pivot determinant has sign $\operatorname{sgn}\sin(a_j-a_i)$. For three outsiders the determinant is the cyclic sum of $\cos b_i\sin b_j\sin b_k\sin(a_k-a_j)$. The registry uses numerical three-element subset mask order. An order bit at which the registered words differ may take either sign throughout the test.

The [nested-direction theorem](../two-pair-refinement/nested_pivots.md) bounds ratios of tilt sines when one doublet straddles a second doublet and an outsider. To reduce the box product further, let $D_A,D_B$ be the vectors from the negative to the positive exterior foot of each incoming pair. On their mutual common normal, the difference of the two $A$ projections in absolute value exceeds or equals the difference of the two $B$ projections in absolute value plus $2d_0$. Consequently $\|D_A-D_B\|\ge2d_0$. The ordinary minimum foot widths of the two groups are $99^\circ$ and $152^\circ$ respectively.

## Exhaustion

For each ordered choice of exterior endpoints sharing a bearing and an inclination, the verifier tests the four crossings of the two pairs. It then enumerates all admissible boxes of each singleton and intersects the crossing and direction tests. Repeated coarse boxes are allowed. Each remaining seven-box product has five independent bearings, five independent inclinations and seven independent phases. The verifier bisects its widest independent coordinate. A bearing or inclination split of an incoming group refines both of its feet together. The closed children cover the parent. A candidate retained at the resolution limit fails the replay. Only the absence of surviving products in every one-degree band excludes the registered determinant words.

Run from the repository root with Python assertions enabled and a C++17 compiler.
    
```sh
python3 research/straddled-outsiders/check_two_incoming.py --workers 3
```
