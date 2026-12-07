# Seven foot-distance templates for nine tangent lines

Assume nine axes tangent to the unit sphere have clearance at least $153/200$. Call a pair of tangency feet **short** when $p_i\cdot p_j\ge c=47/100$, equivalently when its central angle is at most $61.9657\ldots^\circ$. Up to relabeling, the short pairs form a spanning subgraph of one of **seven** explicit graphs. Thus each template imposes 16–22 specified long chords at once. Among all 36 pairs at least **23** are long. Parallel axes and equality are included. The seven templates overlap and additional pairs in a template can also be long.

At the narrower cutoff of chord $383/500=0.766$ a **single path template** suffices. Every nonconsecutive chord in a suitable ordering is longer than the cutoff. [Path theorem and constants](path.md)

## Triangle and degree tests at the larger cutoff

Set $D=(153/200)^2$ and $h=1-D/2$. Every pair satisfies $p_i\cdot p_j\le h$ by the foot-chord bound. Each short segment is an exposed edge of the Euclidean hull. Its endpoints maximize the functional with normal $p_i+p_j$ since $1+c>2h$. In particular the short graph is planar.

At a short edge with dot product $x$, the point-to-line distance forces the line bearing at each endpoint to be within projective angle $w=\arcsin\sqrt{W}$ of the perpendicular to the arc, where
$$
 W=\frac{2-2c-D}{1-c^2}.
$$
Indeed the same expression at $x$ decreases on $[c,h]$. For two edges at a common vertex put $x,y$ for their foot dot products and $z$ for that of the two other feet. The cosine of the included spherical angle is $M=(z-xy)/\sqrt{(1-x^2)(1-y^2)}$. Its maximum for $z\le h$ occurs at $z=h$ and at a corner in $x,y\in[c,h]$. The partial derivative in $x$ has the sign of $xz-y$, so an interior turning point is a minimum, and likewise in $y$. For a short triangle $z\ge c$ also. At $z=c$ the expression decreases in either variable, so its minimum also occurs at a corner. At each of the eight corners the rational test
$$
 (z-xy)^2 < (1-W)(1-x^2)(1-y^2)
$$
holds. Consequently arbitrary pairs of short-neighbor bearings are more than $w$ apart as rays. In a short triangle they are more than $w$ apart even as unoriented bearings.

For completeness, the line directions at the two ends of any short edge have the same nonzero finite slope sign when measured in consistently transported tangent frames, or both are perpendicular to the arc. In the transported frames the squared skew distance for finite slopes $s,t$ is $(1-x)^2(s+t)^2/(1-x^2+s^2+t^2-2xst)$. Opposite signs or a zero slope would give a distance at most $1-x\le1-c<153/200$. A perpendicular direction at exactly one end gives distance $1-x$ as well. In a short triangle perpendicularity at either incident edge would violate the projective separation just proved. The incident signs at each vertex must be opposite, since each one-sided interval has width $w$. Alternation around a triangle is impossible. At a vertex three neighbors on the same side of the axis would have two bearings at distance at most $w$, since the interval on each side has width $2w$. Hence **every short graph is triangle-free with maximum degree four**. [Bearing identity and boundary cases](short_edges.md)

## Two feet have at most two common short neighbors

If two feet $A,B$ had three common short neighbors, $A,B$ would be long by triangle-freeness, and the three neighbors would also be pairwise long. Write $r=\arccos(c)<\pi/2$ here for the *angular* cutoff. The neighbors lie in the intersection of the two closed caps of radius $r$ about $A,B$. Each half of this lens, split by their common great circle, has diameter at most $r$. Two of the three neighbors lie in the same closed half, giving the contradiction.

Here is a proof of the lens bound. If the centers have angular distance $t\ge r$ and the lens is nonempty, then $t\le2r<\pi$. Rotate to centers $(\pm\sin(t/2),0,\cos(t/2))$ and take $y\ge0$. Membership requires $z\ge(\cos r+|x|\sin(t/2))/\cos(t/2)$, so the half-lens shrinks as $t$ increases. It suffices to take $t=r$. Besides its base arc $AB$, its boundary consists of the two small-circle arcs $AU,BU$ ending at the upper common cap-boundary point $U$. The three vertices form a spherical equilateral triangle of side $r$.

For a fixed point $X$ of the half-lens, the minimum of $X\cdot Y$ over that lens occurs at a boundary point, since $-X$ is outside it. Along $AB$, spherical interpolation gives a positive linear combination of $A,B$ whose coefficients sum to at least one, so the dot product is at least the smaller endpoint value. On the small circle about $A$, use the basis $A,e,n$ pointing from $A$ toward $B$ and into the upper half. The arc has parameters $Y=\cos r\,A+\sin r(\cos s\,e+\sin s\,n)$ with $0\le s\le\arccos(c/(1+c))<\pi/2$. Both $X\cdot n\ge0$ and $X\cdot e=(X\cdot B-c X\cdot A)/\sin r\ge0$. Thus $X\cdot Y$ is concave on this parameter interval and its minimum is at an endpoint. The same holds on the other small circle. First applying this result with $X=U$ shows that $U\cdot Y\ge c$ everywhere. Applying it for arbitrary $X$ then proves the claimed diameter bound.

## Hull census, including flat faces

All nine distinct feet are exposed vertices of their convex hull. Nine coplanar feet would lie on a circle of radius at most one, giving some chord at most $2\sin(\pi/9)<153/200$. Thus the hull is three-dimensional. For generic feet it is an inscribed triangulation of the sphere with 21 edges and 14 faces. For flat faces, perturb **only the feet for purposes of identifying a graph** and take a sequence of generic hulls of one type. Each short segment remains exposed under sufficiently small perturbations because its supporting-functional gap is strict. The original short graph is therefore a subgraph of that inscribable type. This argument requires no feasibility of any perturbed packing.

Wagner's theorem connects all simple sphere triangulations on nine vertices by edge flips. Starting from the heptagonal bipyramid and canonicalizing from every ordered face gives 50 types. The accompanying integer quaternions give strictly separated feet ($\|p_i-p_j\|>\sqrt{2-\sqrt2}$) of 49 distinct types. The replay checks every chord, every signed supporting plane, and isomorphism with the corresponding catalog entry. This also shows why the chord threshold alone cannot discard any of these 49 types. [Wagner's flip theorem](https://doi.org/10.21099/tkbjm/1496161326)

The remaining type, index 30 in the replay, contains a four-clique $S$ whose complement consists of three isolated vertices and one edge. An inscribed polyhedron admits strictly positive exterior dihedral weights in units of $\pi$, each less than one, with weights summing to two at each vertex. The sum crossing from the complement of $S$ is greater than eight: the singletons contribute six and the pair contributes $4-2w>2$. Summing from $S$ gives less than eight because it contains internal edges. This rules out the type. [Hodgson, Rivin and Smith, Theorem 1](https://www.ams.org/journals/bull/1992-27-02/S0273-0979-1992-00303-8/)

## Replay and use

```sh
python3 replay_hulls.py
python3 short_cover.py
python3 near_path.py
python3 bearings.py controls.json --radius 1/14 --depth 7
python3 bearings.py ../packing-witness/nine-refined.json --radius 1/425 --depth 9
```

The graph checker enumerates all 1,897 unlabeled triangle-free graphs on nine vertices, deleting a maximum-degree vertex in reverse. It retains the 808 graphs of degree at most four with at most fourteen edges, codegree at most two, and an embedding in one of the 49 hulls. The fourteen-edge preliminary bound follows from planarity and triangle-freeness. Direct enumeration leaves no graph with more than thirteen edges. The checker finds a spanning embedding of each of the 808 in one of the seven masks `TEMPLATES`. Bit $j(j-1)/2+i$ represents $ij$, $i<j$. A template is a supergraph, so edges it contains need no extra constraint. On every nonedge impose $p_i\cdot p_j\le47/100$, a safe closed relaxation of the strict long-pair condition. Keep the original line constraints on all pairs. The labeling for this cover can differ from the path ordering.

For each inscribable hull we also checked an entire product of foot neighborhoods of chord radius $1/14$, allowing every choice of the nine tangent bearings. All 49 neighborhoods are excluded at clearance $153/200$ in 105,185 interval-pair tests. The refined near-optimal packing gives a separate, harder test; all bearings are excluded within foot radius $1/425$ at that clearance. Continuous coverage of each whole hull or each of the seven templates remains open. [Exact bearing replay](bearings.md)
