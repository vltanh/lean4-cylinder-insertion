# A spherical cap containing at most three tangency feet

**Theorem.** Suppose unit-sphere tangent lines have pairwise distances at least $7653/10000$. A closed spherical cap of height $H=12663/20105$ contains at most three of their tangency feet. Its angular radius is $2\arctan(61/128)>50.96^\circ$. This includes parallel lines and attained clearances.

A rational four-axis configuration has all six distances greater than the octagonal clearance and fits in a cap of height $0.62284$. Thus at octagonal clearance the infimum of the four-foot cap radius is between $50.9614^\circ$ and $51.4762^\circ$. [Rational control](check_four_cap_control.py)

## Geometric consequences

Write $G$ for the Gram determinant of three unit feet $p,q,r$ and $L=\|(q-p)\times(r-p)\|^2$. The feet are distinct and $L>0$. If $G\ge H^2L$, a unit normal of their affine plane has dot product $\sqrt{G/L}\ge H$ with each of the three. Every other foot has strictly smaller dot with that pole. The plane exposes exactly the indicated triangle. Thus in any nine-axis packing at most **14 of the 84** foot triples have $G\ge H^2L$, and all these triples must be faces of the same hull. The nine feet span three dimensions since on a circle of radius at most one some pair has chord at most $2\sin(\pi/9)$. A triangulated boundary on nine vertices has fourteen triangular faces.

Join feet whose dot product is at least $c$. At $c=477/1000$ the graph has **no four-cycle**. Suppose $p,q,r,s$ formed one, in cyclic order. The [two-neighbor verifier](check_two_neighbors.cpp) with `--cycle` proves $p\cdot r,q\cdot s<z=73/500$. It uses the conditioned three-foot calculation with lower dots $(z,c,c)$ in place of $(3/20,1/2,1/2)$. The Gram determinant is positive by the eight corner values, and the same 27 bearing charts exclude 2,201,173 boxes or their descendants, to maximum depth 53.

Put $t=\|p+r\|/2$ and $t'=\|q+s\|/2$. Summing the four edge dots gives $4tt'\ge(p+r)\cdot(q+s)\ge4c$. Choose the larger half-norm as $t$. Then $\sqrt c\le t<\sqrt{(1+z)/2}$. The midpoint pole $(p+r)/(2t)$ has dot $t$ with its endpoints and dot at least $c/t$ with $q,s$. All four would fit in the forbidden cap, since $H^2<\min(c,2c^2/(1+z))$.

At $c=49/100$ the graph also has **maximum degree two**. The same verifier with `--degree` yields $z=82/625$ in 22,916,161 boxes to depth 71. As in the [bearing aperture proof](two_neighbors.md), each neighbor lies in one of two arcs around the perpendiculars to the axis, with aperture $W$ satisfying $\cos W\ge1-2(2(1-c)-D)/(1-c^2)$, where $D=366/625$. The angle $A$ between any two such neighbors satisfies $\cos A<(z-c^2)/(1-c^2)$. These two rational bounds are equal since $z=4c+2D-3$. Therefore no two neighbors lie in the same arc. The three-foot inequality also precludes triangles since $z<c$. Every component is an isolated vertex, a path or a cycle of length at least five. The 9-vertex case has at most nine edges with angular length at most $\arccos(49/100)>60.65^\circ$.

## Covering all four poses

Let $R=61/128$, with $H=(1-R^2)/(1+R^2)$. If four feet lie in a closed cap of this height then some such cap has two feet on its boundary. Indeed the set of eligible poles is the intersection of four closed caps of the same radius less than $90^\circ$. From any interior pole move continuously until an inequality is tight. On the boundary circle of that tight inequality, every other distinct foot fails its inequality somewhere. For its angular separation $\gamma>0$ from the first foot, the minimum dot with a point on the boundary circle is $H\cos\gamma-\sqrt{1-H^2}\sin\gamma<H$. Following the circle to the first exit from eligibility produces two tight inequalities. The argument also covers a unique eligible pole.

Place that pole at the north pole. Use stereographic coordinates $x,y$ for each foot and the rotation with quaternion $(1,-y,x,0)$ normalized to unit length. It sends the north pole to
\[
p=(2x,2y,1-x^2-y^2)/(1+x^2+y^2).
\]
The cap is precisely $x^2+y^2\le R^2$. Choose one boundary foot at $(R,0)$ and reflect across the $xz$-plane if needed to put the second boundary foot on the upper semicircle. Its disk coordinates are $(-2Rv,R(1-v^2))/(1+v^2)$ for $-1\le v\le1$. The other two feet range over the full disk; interchange them to sort their $x$-coordinates. At each foot rotate the horizontal bearing $((1-t^2)/(1+t^2),2t/(1+t^2),0)$ by its quaternion. Every unoriented direction occurs for some $-1\le t\le1$. These are nine bounded real variables.

## Exact box exclusions

The normalized quaternion map has differential of norm at most one in the disk coordinates. This follows by differentiating normalization on vectors of norm at least one. Two resulting rotations $U,U_0$ satisfy $\|U-U_0\|_{\mathrm{op}}\le2\|q-q_0\|$ for their unit quaternions. The chart therefore has rotation error at most $2\|(\Delta x,\Delta y)\|$. For the semicircle coordinate and for the bearing chart the exact unit-circle chord between parameters $v,v_0$ is $2|v-v_0|/\sqrt{(1+v^2)(1+v_0^2)}$. The code bounds the denominator below by $1+\min_{\rm box}|v|^2$.

For each axis box it encloses the center foot and direction by integer interval arithmetic. Let $e_p,e_u$ be the Euclidean rounding errors of their chosen center vectors. Let $a$ be a proposed signed line parameter, $\eta$ the box rotation error and $\xi$ its unit bearing chord error. The actual point with parameter $a$ differs from the approximated center point by at most
\[
e_p+|a|e_u+\eta\sqrt{1+a^2}+|a|\xi .
\]
The rotation acts on a vector of norm $\sqrt{1+a^2}$ before the separate bearing error is charged. For two boxes the checker proposes rational parameters with denominator $2048$. If the central point distance plus the two error bounds is strictly less than $7653/10000$, every line pair in the boxes is incompatible. This test uses actual points on the lines and requires no division by a direction cross product.

A triple of current foot boxes may also violate the [three-foot diameter bound](README.md), the [two-neighbor bound](two_neighbors.md), or the [three-foot cap bound](cap.md). For the last criterion a nonzero integer pole $n$ certifies exclusion if $n\cdot p_0\ge\|n\|(19/25+e)$ for each stored approximate foot $p_0$ and its total position error $e$. Floating point only proposes poles and line parameters. Integer inequalities and integer-corrected square roots decide every exclusion.

The verifier bisects an interval into two closed intervals, first dividing the first bearing into sixteen closed shards. It also discards boxes wholly outside the disk or the sorted-foot domain. Reaching the depth or coordinate limit fails the verification. Shards can be replayed separately by giving the binary an integer from 0 through 15. The sixteen shards visit 1,113,171,966 boxes and reach maximum depth 78. Running it without arguments checks every shard.

```sh
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_four_cap.cpp -o /tmp/cylinder-four-cap
/tmp/cylinder-four-cap
python3 check_four_cap_control.py
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_two_neighbors.cpp -o /tmp/cylinder-two-neighbors
/tmp/cylinder-two-neighbors --degree
/tmp/cylinder-two-neighbors --cycle
```
