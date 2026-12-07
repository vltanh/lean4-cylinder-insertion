# The diameter of three tangency feet

**Theorem.** For any three lines tangent to the unit sphere with pairwise squared distances at least $D=366/625=0.5856$, some two tangency feet have dot product strictly below $51/200=0.255$. Their spherical distance exceeds $75.2^\circ$. This applies when some axes are parallel and when a clearance is attained with equality. In particular it applies at $7653/10000$ and at the octagonal threshold $d=\sqrt{2-\sqrt2}$.

A rational three-axis example at clearance strictly above $d$ has all its foot angles below $75.246^\circ$. Thus the best possible universal lower bound on the angular diameter of three feet at $d$ lies in an interval shorter than $0.046^\circ$.

## The three edge tests

Suppose all three foot dot products belong to $[0.255,0.7072]$. The upper endpoint is $1-D/2$, since a foot chord joins points on the two lines. Relabel the feet so the successive edge dots $e_0,e_1,e_2$, with indices modulo three, are in increasing order. All six edge permutations are induced by vertex permutations. Choose the orientation of space so the determinant of the three feet is positive. Its square is
$$
G=1+2e_0e_1e_2-e_0^2-e_1^2-e_2^2 .
$$
The minimum of this separately concave polynomial on the dot box occurs at a corner, and all eight corner values are positive.

At foot $p_i$ use the positively oriented tangent frame whose first vector follows the outgoing great-circle arc to $p_{i+1}$. Write its unoriented line bearing as $(x_i,1)$. Indeed, a direction along the first vector would pass at distance $1-e_i\le0.745<\sqrt D$ from the next foot. For general bearing the squared point-to-line distance is $2(1-e_i)-(1-e_i^2)x_i^2/(1+x_i^2)$. It follows that
$$
x_i^2\le\frac{2(1-e_i)-D}{D-(1-e_i)^2}
\le\frac{2(1-0.255)-D}{D-(1-0.255)^2}<6.5^2 .
$$

For edge $i$ put $j=i+1$, $k=i+2$, $e=e_i$, $f=1-e$, $C=e_k-e_i e_j$, and $S=\sqrt G$. The interior angle at $p_j$ from its outgoing bearing to the returning bearing has cosine and sine proportional to $(C,S)$ with positive scale. Thus the endpoint bearings in parallel-transported frames are proportional to $(X,1)=(x_i,1)$ and $(Y,V)=(x_j C+S,C-x_jS)$. Using a returning frame instead of the forward-transported frame reverses both vectors in that tangent basis and preserves the line.

The two distances from each foot to the opposite line give the necessary inequalities
$$
(2f-D)(1+X^2)\ge(1-e^2)X^2,
\qquad (2f-D)(Y^2+V^2)\ge(1-e^2)Y^2.
$$
For the third test place the feet at $(0,0,1)$ and $(\sqrt{1-e^2},0,e)$. The directions can now be taken as $(X,1,0)$ and $(eY,V,-\sqrt{1-e^2}Y)$. Their scalar triple product with the foot difference is $\pm f(Y+XV)$. Squared clearance gives
$$
[D-f^2](Y-XV)^2 + D(1-e^2)X^2Y^2
\le 2f(2f-D)XYV.
$$
This follows by expanding the squared triple-product comparison with $D$ times the squared cross product. It remains necessary at parallel directions, where the cross product vanishes.

The checker encloses all three tests on each edge. It rejects only a strict violation or a box empty by edge sorting or negative Gram determinant. It bisects the six-dimensional starting box into closed children using integer intervals on a grid of $10^{-6}$. Integer products are rounded outward. Integer multiplication and comparison correct the floating starting guess for each square root. The replay excludes all 194,416,735 visited boxes or their descendants and reaches depth 95. The rational control uses the first and third columns of each displayed quaternion rotation matrix for the foot and direction.

```sh
python3 check_constants.py
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_triangle.cpp -o /tmp/cylinder-foot-triangle
/tmp/cylinder-foot-triangle
```

The [cap bound](cap.md) puts at most two tangency feet in any closed cap of radius $\arccos(19/25)$. In particular, at least 15 of the 36 foot angles in a nine-line packing would have to exceed 81 degrees.

The [conditioned triangle bound](two_neighbors.md) shows that two angles at most 60 degrees force the third angle past 81 degrees. At most two such neighbors can meet any one foot.

## Consequences for the nine feet

Join two feet when their dot product is at least $c=51/200=0.255$. This allows a distance greater than $75.2^\circ$. The [seven foot-distance templates](../foot-hulls/README.md) still cover all such short graphs, so **at least 23 of the 36 foot angles exceed $\arccos(51/200)$**. The following arguments give the conditions used by that census.

* The triangle theorem makes this graph triangle-free. In fact any two short neighbors of one foot have dot product below $0.255$.
* Each short segment with endpoints $p,q$ is an exposed edge of the hull. If a third foot $r$ had $(p+q)\cdot r\ge1+p\cdot q$, both $r\cdot p$ and $r\cdot q$ would be at least $p\cdot q$, creating a short triangle.
* At each foot, any two neighbors have incident dots $x,y\ge c$ and opposite dot $z<c$. Their outgoing spherical bearings make an angle $A$ with
$$
\cos A=\frac{z-xy}{\sqrt{(1-x^2)(1-y^2)}}
<\frac{c-c^2}{1-c^2}=\frac{c}{1+c}<\cos 72^\circ .
$$
  At fixed $z=c$ the partial derivative in $x$ has sign $xc-y<0$, and likewise for $y$. Every gap between cyclically consecutive bearings therefore exceeds $72^\circ$. Five neighbors would have total gap greater than $360^\circ$.
* Two feet have at most two common short neighbors by the [spherical half-lens diameter bound](../foot-hulls/README.md#two-feet-have-at-most-two-common-short-neighbors), which applies at every angular cutoff below $90^\circ$ once short triangles are excluded. The nine feet span three dimensions, since nine on a circle of radius at most one have a pair at distance at most $2\sin(\pi/9)<\sqrt D$. The inscribable-hull and finite graph census therefore apply with the new cutoff.

At least **two vertex-disjoint pairs** also have dot product at least $(2\sqrt2-1)/7$. Indeed every eight feet contain a pair of dot product at least $(2\sqrt2-1)/7>51/200$ by the solved eight-point Tammes problem. A nonempty pairwise intersecting edge family in a triangle-free graph is a star, which would disappear on deleting its center. [Eight-point Tammes theorem and references](https://wkusner.github.io/atlas/tammes/solved-n08/)

## Wider separation from a parallel pair

Let two parallel axes at the target have feet at separation $\gamma$, and suppose a third axis has a distinct direction. Write $s=7653/10000$. The next two conclusions require only clearance $s$ to the third axis, and $\gamma\ge45^\circ$ for the doublet. They apply whenever the third axis lies on the same signed side of both endpoints in their common-normal projection.

| Doublet width | Necessary foot angle to the third axis |
| --- | --- |
| $45^\circ\le\gamma\le152^\circ$ | One endpoint makes an angle greater than $81.5^\circ$. |
| $82^\circ\le\gamma\le152^\circ$ | One endpoint makes an angle greater than $90^\circ$. |

Project the third foot to the transverse disk of the doublet, obtaining $v$. In disk coordinates put its two original feet at $E_\pm=(C,\pm S)$ with $C=\cos(\gamma/2)$ and $S=\sin(\gamma/2)$. Scalar projection on the common unit normal separates $v$ from both endpoints by $s$ on the same side. It therefore separates $v$ from the entire segment $E_-E_+$, whose planar distance from $v$ is at least $s$.

Suppose both endpoint dots with the new foot are at least $m\ge0$. This places $v=(x,y)$ in the unit disk subject to $Cx-S|y|\ge m$. The region is empty if $m>C$. Otherwise it is the convex hull of the tip $(m/C,0)$ and the unit-circle arc $|\theta|\le\arccos m-\gamma/2$, since its two straight boundary segments run from the tip to the arc. Distance to a segment is convex, so it suffices to bound it on these generating points. Its value at the tip is $|C-m/C|$. On the arc when $|\theta|\le\gamma/2$, the nearest point has the same vertical coordinate and the distance is at most $1-C$. On the rest of the arc the closest point is the nearer endpoint, at distance at most
$$
2\sin\left(\tfrac12\max\{0,\arccos m-\gamma\}\right).
$$
Here $m\ge0$ ensures $|\theta|\le90^\circ$, where $|\sin\theta|$ increases with $|\theta|$. Taking $m=147/1000$ for the first row and $m=0$ for the second gives three upper bounds strictly below $s$ in each case. Also $\cos81.5^\circ>147/1000$. The rational Taylor checks are included in the constants replay.

At the short-graph cutoff $c=51/200$, an outsider adjacent to **both** endpoints of a doublet must therefore lie between them in their common-normal projection. Indeed the first table row excludes a same-side outsider for widths up to $152^\circ$. At larger widths every outsider makes an angle of at least $\gamma/2\ge76^\circ$ with one endpoint by the spherical triangle inequality.

Consequently at most **two of the four cross pairs between any two doublets are short**. Three short edges would give an outsider adjacent to both endpoints on each side, forcing both projected intervals to straddle a point of the other. All cross heights differ by at least $s$, so their sorted list can change doublet label at most twice because $3s>2$. Straddling on both sides would require three changes.

The optional [doublet-neighbor constraints](doublet_neighbors.py) add these conclusions to an angular instance that already declares the cross-group flags `footlong{p}x{q}` and the foot azimuths `a{p}`. Set the physical long flag exactly when the dot is strictly below the chosen cutoff, which must be at least $51/200$. The generator adds one long-pair disjunction per doublet and outside foot. It guards the disjunction by $152^\circ\le|a_p-a_r|\le208^\circ$ when the doublet straddles that foot and its type does not already require a $152^\circ$ minimum width. It also makes every three-edge subset of a cross-doublet block contain a long edge. These clauses require genuine eight-ring lower widths for each retained doublet and cross-group clearance at least $7653/10000$. Independent small rigid motions of the groups preserve their widths and can maintain this cross-group clearance.

There is also a common hemisphere for all the outsiders on the same projected side of both members of a doublet of width $91^\circ\le\gamma\le152^\circ$. Each such foot $q$ satisfies $(E_++E_-)\cdot q<0$. Indeed the projected half-disk $x\ge0$ is the convex hull of the unit-circle arc $|\theta|\le90^\circ$. For $|\theta|\le\gamma/2$ its distance to the segment is at most $1-C$, and for $\gamma/2\le|\theta|\le90^\circ$ it is at most $2\sin((90^\circ-\gamma/2)/2)$. Both upper bounds are strictly below $s$ throughout the given interval. Convexity excludes the entire half-disk.
