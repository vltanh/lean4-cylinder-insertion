# Three cyclically straddling parallel pairs admit no seventh line

Let three pairs of unit-sphere tangent lines have three distinct directions. On the common normal of two directions, say that one pair **straddles** the other if its two projected feet lie on opposite sides of both of the other's projected feet. Suppose the first pair straddles the second, the second straddles the third, and the third straddles the first. No tangent line in a fourth direction can give these seven lines minimum clearance $7653/10000$. In particular, the entire cyclic family is excluded at the octagonal clearance, including equality. The theorem requires only the eighteen cross-group inequalities involving the cycle and the seventh line. The three within-pair inequalities can be omitted.

## The tetrahedron of four directions

First take four generic directions. Choose unit representatives $u_i$ so their unique linear dependence has positive coefficients. The four supporting planes $u_i\cdot x=1$ bound a tetrahedron circumscribing the unit sphere. Positive spanning gives boundedness, and each plane has a two-dimensional face since its point $u_i$ satisfies the other three inequalities strictly. On face $i$ take the oriented edge rays $n_{ij}=(u_i\times u_j)/\lVert u_i\times u_j\rVert$. These are tangent directions of the consistently oriented boundary edges, and $n_{ji}=-n_{ij}$. A tangency foot $p$ of an axis in group $i$ is a unit vector in $u_i^\perp$. For another foot $q$ in group $j$ the line distance is
$$
|p\cdot n_{ij}+q\cdot n_{ji}|.
$$

Number the three doublets $0,1,2$ in cycle order and let $3$ be the singleton. On doublet face $i$ list the incident edges as incoming, outgoing, singleton. On face 3 use the order $0,1,2$. Set the first edge ray at azimuth zero, and choose the sense on that face so the second ray is in the upper half-plane. If $A,B,C$ are the interior angles opposite the three listed edges, their ray azimuths are $0,180^\circ-C,180^\circ+B$. Each projected foot coordinate is now the cosine of its azimuth minus this ray azimuth.

Label the doublet endpoints so the outgoing signed sum is positive at its first endpoint and negative at its second. Write $d_0=7653/10000$. On the incoming ray, each foot has absolute projection at most $1-d_0$, since both signed clearances to the straddling pair must hold. The outgoing projection of the positive endpoint is at least $2d_0-1$, because the next pair has incoming absolute projection at most $1-d_0$. An endpoint in the lower half-plane has projection on the upper outgoing ray at most its absolute incoming projection. Since $2d_0-1>1-d_0$, the positive endpoint is in the upper half-plane and the negative endpoint is in the lower one. This gives the two short initial azimuth intervals in the checker.

The six clearance signs against the singleton have 64 patterns. Cyclically permuting the doublets and inverting all seven feet preserve feasibility. Inversion also exchanges the two labels of each doublet when restoring the outgoing convention. These operations reduce the census to fourteen patterns. In patterns 21 and 42 every doublet straddles the singleton. The three face-3 rays then lie in two opposite intervals about the perpendiculars to its foot, each of angular width at most $2\arcsin(1-d_0)$. The positive edge-length weighted sum of the three rays is zero, so both intervals occur. By a cyclic permutation place the isolated ray first. The angle between the other two rays is at most the stated width, hence the interior angle opposite the first ray is at least its supplement. Inversion permits the singleton azimuth to be in the upper half-plane in these two patterns.

## Exact interval proof

The checker covers all twelve face angles and seven foot azimuths. Each face angle sum is $180^\circ$. The three angles at a tetrahedron vertex are the sides of a spherical triangle cut out by its edge rays. They satisfy all triangle inequalities and their sum is at most $360^\circ$.

Write $A_{ij}$ for the angle of face $i$ opposite its common edge with face $j$. By the planar sine rule the common length is $D_i\sin A_{ij}=D_j\sin A_{ji}$, where $D_i$ is the circumdiameter of face $i$. On every directed cycle of faces, the product of the forward sines equals the product of the reverse sines. The checker tests the four triangles and three quadrilaterals using integer interval products. These are necessary conditions on an actual tetrahedron.

On each cross-group edge, an upper bound $U$ on one signed cosine forces the other signed cosine to be at least $d_0-U$. Inverting a monotone cosine table restricts the difference of the foot and ray azimuths to a union of circular intervals. Intersecting those intervals with the old difference range produces enclosures for both azimuths. The checker bisects each surviving box into two closed children and accepts only if every leaf contradicts a necessary inequality.

Angle endpoints are integers in units of $1/64$ degree, and cosine bounds are integers in units of $10^{-6}$. A grid point immediately beyond the last possible point supplies an outward inverse-cosine bound for a real angle. The Taylor sums for sine through alternating terms seven and eight enclose the first quadrant, with every operation rounded outward using integer division. The table uses $3.141592653589793<\pi<3.141592653589794$. All circle extrema are included. Hitting the grid limit with a surviving box returns failure.

For nongeneric directions, approximate the four distinct directions by generic ones, moving whole parallel groups rigidly. All eighteen signed distances converge because the four limiting directions are distinct. Along a subsequence the finite sign choices are constant and the bounded angles and azimuths converge. Their limits satisfy the closed inequalities at the original clearance, including the sine-product equations even if a face flattens. The checker excludes these limiting data as well.

From the repository root, run

```sh
python3 research/cyclic-doublets/replay.py --workers 4
```
