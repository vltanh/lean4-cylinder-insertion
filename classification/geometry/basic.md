# Direction restrictions at the insertion radius

Use tangent lines to the unit sphere, with required distance $d=2\sin(\pi/8)$. The point $p$ on a line closest to the origin is its unique tangency point. A direction class is a set of parallel lines. Only distinct lines in configurations with positive separation occur below.

## Coplanar directions

For any $N\ge 2$, the largest minimum line distance among configurations whose directions lie in a common plane is exactly $2\sin(\pi/N)$. Let $z$ be a unit normal to that plane. Rotate each direction class rigidly about $z$ until all axes are parallel. Within-class distances stay fixed. Between two formerly nonparallel lines, the original distance equals the absolute difference in height along $z$, since the two horizontal projections meet. After rotation the actual distance is at least that difference. The new feet lie on a unit circle, where two of $N$ points have angular spacing at most $2\pi/N$. A parallel regular polygon attains equality.

## No eight coplanar directions among nine

Suppose eight directions are horizontal with respect to $z$. For each distinct direction class choose a horizontal unit vector $w$ normal to the class. Write its feet as $p=h z+a w$. The flattening argument above maps each foot to $(a,h)$ on the unit circle. The required separation forces these points to form a regular octagon. If adjacent vertices come from different classes, their original distance was exactly $|h_i-h_j|$. To attain $d$, the octagon edge must be parallel to the height axis. A nonconstant cyclic labeling needs at least two class changes. An octagon has at most two such edges, and they are opposite. Hence either all eight lines are parallel, or they form two parallel bundles of four with feet respectively on the upper and lower semicircles. In transverse coordinates the upper feet are at angular positions $\pi/8,3\pi/8,5\pi/8,7\pi/8$, measured from the horizontal, and the lower feet have the reflected positions.

In the all-parallel case, adding any ninth direction leaves all nine directions coplanar. In the two-bundle case, a ninth line parallel to either bundle also leaves all directions coplanar. These possibilities violate the $N=9$ bound.

For a ninth line nonparallel to the upper bundle, project it onto the plane transverse to that bundle. Its projection is a line. Distance to any of the four bundle axes equals planar distance from the corresponding foot to this projected line. If all four distances are at least $d$, the feet lie on the same side of the projected line. Indeed, consecutive feet separated by the projected line would be at least $2d$ apart, while their chord length equals $d$. The same lower bound on distance to the projected line therefore holds on their convex hull.

Every point on the upper unit semicircle is within $2\sin(\pi/16)<d$ of one of its four feet. The closed neighborhood of the convex hull with this smaller radius is convex and hence contains the whole upper half-disk. If the ninth foot has nonnegative height, its projection belongs to this half-disk, contradicting the preceding distance bound. The lower bundle excludes nonpositive height. Thus every eight directions of a nine-line witness would have to span three dimensions.

## Maximum parallel multiplicity

A nonparallel line cannot clear six parallel lines. Project to their transverse plane. Its projected line has equation $n\cdot x=y$ with $n$ a unit vector and $|y|\le1$, since it contains the projected ninth foot. The six feet would lie in the portion of the unit circle satisfying $|n\cdot x-y|\ge d$, pairwise at angular spacing at least $\pi/4$.

If just one cap is present, its angular length is at most $2\arccos(d-1)<5\pi/4$. It fits at most five feet. If two caps are present, their angular lengths total $2\arccos(d-y)+2\arccos(d+y)\le4\arccos d<\pi$. Here $d\pm y\in[0,1]$ and $\arccos$ is concave on this interval. Six feet distributed over two arcs require total length at least $4(\pi/4)=\pi$. This also covers a cap consisting of one endpoint. Thus a nine-line witness has at most five parallel lines.

## Mirror symmetry

Consider reflection in the horizontal plane. A line exchanged with its mirror must be horizontal, since any crossing point in that plane would belong to both lines. Each such pair has heights $\pm h$, with $h\ge d/2$. Two upper lines from different exchanged pairs must be parallel. Otherwise their distance is their height difference, which is at most $1-d/2<d$. Thus all exchanged lines belong to a single horizontal direction class, and there are at most two exchanged pairs by the multiplicity bound.

A line fixed by reflection is vertical or lies in the reflecting plane. All fixed lines in that plane are parallel to one another, since nonparallel lines there intersect. At most two parallel tangents lie in the plane. If no such line exists, all directions are coplanar. If there is exactly one, the other eight directions belong to at most two classes, which the preceding eight-direction result excludes. If there are two, their feet are opposite unit vectors $\pm w$ on the horizontal unit circle. Each vertical foot $p$ must satisfy $|w\cdot p|\le1-d$. The allowed set consists of two arcs each of length $2\arcsin(1-d)<\pi/4$, so at most two vertical feet fit. The total is at most four exchanged lines, two in-plane lines, and two vertical lines. The case with no exchanged lines has all directions coplanar from the outset.

More generally an orientation-reversing orthogonal symmetry permutes the nine lines and must have a cycle of odd length. The corresponding odd power fixes a line and its unique foot, and still reverses orientation. An orthogonal transformation of three-space with determinant $-1$ and a nonzero fixed vector is a plane reflection. Thus every possible witness has only orientation-preserving symmetries.

## The remaining symmetry groups

A rotation of finite order $m\ge3$ acts freely on the nine lines. In fact, a line with a nontrivial stabilizer in this cyclic group would have its foot on the rotation axis. Its entire orbit would then share that foot. A singleton orbit is also impossible because the generator rotates the tangent plane through an angle different from $0$ and $\pi$. Thus $m$ divides nine. The possibilities $m=3,9$ each give a rotation of order three, excluded by the separate exact threefold certificate. There are no infinite-order symmetries. Any symmetry permutes the nine feet and a symmetry fixing every foot is the identity among rotations because at least two feet are non-collinear.

The remaining nonidentity rotations therefore have order two. A finite group all of whose nonidentity elements have order two is abelian. Distinct commuting half-turns in three dimensions have perpendicular axes, so two such half-turns would generate the four-element group of half-turns about an orthogonal frame. Each line would have stabilizer of size at most two (a rotation fixing a tangent line is the identity or the half-turn about its foot). Its orbit under this group would have even size, impossible in a nine-line configuration. With the mirror result above, the sole possible nontrivial symmetry group is generated by one proper half-turn.
