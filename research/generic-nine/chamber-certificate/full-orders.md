# An excluded determinant order in every open sign class

At clearance $q=153/200$, each of the 1,018 open sign classes has an archived determinant order for which no choice of nine tangent lines works. The conclusion covers all directions with those determinant signs and all choices of feet. Other determinant orders in the same class require their own proofs.

The combined checks exclude 1,950 of the 2,036 labelled orders. They cover 933 of the 1,018 integer orders and 1,017 of the 1,018 signed conic orders. Both are excluded in 932 classes. Of the 86 remaining samples, 85 are integer orders and one is the conic order of class 874.

| Certificate | Additional labelled orders excluded |
|---|---:|
| [Six-axis restrictions](README.md) | 1,388 |
| Nine-axis signed bearings | 561 |
| [Shared-normal inequality for class 70](conic70.md) | 1 |
| **Total** | **1,950** |

Class 770 illustrates the gap in coverage. Its two archived orders are excluded, yet a [third, physically realizable determinant order](word770.md) passes the nine-axis angular tests at $153/200$. Its verified physical clearance is greater than $3/25$. The [seven-axis constructions](../seven-signs/README.md) also show that every pair-sign assignment on seven axes is physically realizable above the target.

## Signed bearings

Let $u_i$ and $p_i$ be the unit direction and unit foot of line $i$. For edge $ij$, let $S_{ij}$ be its prescribed pair sign and put
$$
 N_{ij}=S_{ij}\frac{u_i\times u_j}{|u_i\times u_j|}.
$$
Thus $N_{ji}=-N_{ij}$. Measure angles in degrees. At the two ends of the edge let $g_{ij},g_{ji}$ denote the signed angles from the foot to its respective target normal in its oriented tangent plane. The pair clearance is
$$
 d_{ij}=(p_i-p_j)\cdot N_{ij}=\cos(g_{ij})+\cos(g_{ji}).
$$
Consequently $|g_{ij}|$ and $|g_{ji}|$ obey the rational weighted upper bounds from the six-axis proof. Each absolute angle is at most 104 degrees. The cosine table supplies outward bounds on integer-degree intervals. For the equal-weight bound, the sum-of-cosines identity gives $2\cos((|g_{ij}|+|g_{ji}|)/2)\ge d_{ij}$ because the pair clearance is positive. [Pair bounds and their derivation](../../../classification/geometry/skew46/proof.md)

The triple determinant signs specify the cyclic order of the eight common unoriented normal lines at each vertex. Choose the reference normal as angular origin. Write their representatives in its initial semicircle in increasing order $0=z_0<z_1<\cdots<z_7<180$. After rotating the origin by 180 degrees if required, the first target has coordinate zero. Each other target has coordinate $T_j=z_k$ or $z_k+180$, fixed by the prescribed signs. If the signed angle of the first target from its foot is $r$, then for a Boolean $c_j$,
$$
 g_{ij}=r+T_j-360c_j .
$$
Indeed, $-104\le r\le104$ and $0\le T_j<360$. At most one full turn can be subtracted to place $g_{ij}$ in $[-104,104]$. In increasing target order the $c_j$ are nondecreasing. An auxiliary variable $a_{ij}\ge |g_{ij}|$ allows the pair bounds to be imposed by rational linear inequalities. Their coefficients are nonnegative, and a physical assignment may take $a_{ij}=|g_{ij}|$.

For a triple, denote its three spherical interior angles by $A,B,C$. At vertex $i$, the angle is the smaller angle between the outgoing normals $u_i\times u_j$ and $u_i\times u_k$. This equals a difference of two ordered $z$ coordinates or its supplement. A nondegenerate triangle on the unit sphere satisfies
$$
 A+B+C>180,\qquad A+B-C<180
$$
and the two other inequalities obtained by cycling the angles. The first follows from positive spherical area. Replacing one vertex by its antipode supplements the other two angles, giving each of the latter three inequalities. The rows marked weak use non-strict inequalities for the orders and triangle angles. These also contain every physical assignment.

For each row of [full-orders.csv](full-orders.csv), the verifier reconstructs the sign mask and all 84 direction determinants from the pinned archive. It checks that the rational linear constraints and Boolean choices are jointly unsatisfiable. Relabelling, reversing directions and reflecting a configuration transport the exclusion together with its two sign arrays.

## Reproduction

The complete replay takes a pinned PR #4 direction archive as described in the [six-axis instructions](README.md). It checks all three certificate families and writes a table of the exclusions for every sign class.

~~~sh
python3 research/generic-nine/chamber-certificate/check.py /tmp/skew-directions-pr4.json \
  --workers 4 --all-orders --table /tmp/generic-nine-orders.csv
~~~

The shorter nine-axis replay is available separately.

~~~sh
python3 research/generic-nine/chamber-certificate/check_full_orders.py /tmp/skew-directions-pr4.json --workers 4
~~~
