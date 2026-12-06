# Shared foot contacts and a lower bound on the number of contacts

Let the clearance of distinct lines tangent to the unit sphere be at least \(R\), where \(153/200\le R\le 87/100\). A *foot contact* of a line with an anchor occurs when their distance is \(R\) and the closest point on the first line is its unit tangency foot.

1. Two anchors cannot have two distinct common foot-contact neighbors.
2. One anchor has at most three foot-contact neighbors.
3. If a nine-line maximizer at or above the eight-ring threshold is selected first to have as few direction classes as possible and then as many contacting axis pairs as possible, and its nine directions are distinct, it has at least **twelve contacts**.

The interval contains the entire range needed in the third statement. At least eight of the axes would otherwise contradict the seven-ring noninsertion bound \(R<2\sin(\pi/7)<0.87\). The first two statements require no equilibrium assumption. The third is used for the all-distinct branch of the maximization argument. [Seven-ring bound](https://arxiv.org/abs/2610.13972)

## A complete parametrization with one shared neighbor

Fix anchor \(A=e_1+\mathbb R e_3\). A foot-contact neighbor touches the unit sphere at a point \(P\) on the radius-\(R\) tube about \(A\). Its line is tangent to both surfaces there. Their normals are independent. If the tube normal were parallel to \(P\), then \(P\cdot e_3=0\), and the elementary plane-circle equations would force \(R=0\) or \(R=2\) for tangency of the two circles. The full intersection curve has the parametrization

\[
 K=\sqrt{R(2-R)},\quad b=\sqrt{2R+R^2+K^2\cos^2 t},\qquad
 P(t)=\left(1-\tfrac12(R^2+K^2\cos^2t),\ \tfrac12 K\sin(t)b,\ K\cos t\right).
\]

Indeed, writing \(P=(x,y,z)\), the two surface equations give \(x=1-(R^2+z^2)/2\) and \(y^2=R^2-(R^2+z^2)^2/4\). In particular \(|z|\le K\), and the sine sign gives both choices for \(y\). Differentiating gives
\[
 P'(t)=\left(K^2\cos(t)\sin(t),\ \tfrac12K\cos(t)(b-K^2\sin^2(t)/b),\ -K\sin t\right).
\]
This derivative is nonzero, including at \(\sin t=0\). Put \(U=P'/\|P'\|\) and \(F(t)=[P,U\times P,U]\). This is a proper rotation. The unique possible neighbor axis through \(P\) has direction \(\pm U\). [Earlier trace parametrization](../contact-cover/trace/three_turning_neighbors.md)

Suppose \(C,D\) have foot contacts with both \(A\) and \(B\). In the coordinates of \(A\) write the frames of \(C,D\) as \(F(a),F(h)\). In coordinates in which \(B\) is the reference anchor, the frame of \(C\) has the form \(F(b)\), up to reversal of its axis. Therefore an isometry placing \(B\) in the coordinates of \(A\) is
\[
 G=F(a)\operatorname{diag}(1,\epsilon,\epsilon)F(b)^T,\qquad \epsilon\in\{-1,1\}.
\]
Every possible \(B\) occurs this way. Put \(p=Ge_1, u=Ge_3\) and \((P,U)=(P(h),U(h))\). The two necessary equations for a foot contact between \(D\) and \(B\) are
\[
 2-R^2-2P\cdot p-(P\cdot u)^2=0,\qquad U\cdot p+(P\cdot u)(U\cdot u)=0.
\]
The first is the squared point-to-line distance. The second expresses perpendicularity to \(U\) of the displacement from the closest point on \(B\) to \(P\).

The checker ranges over all four parameters \((R,a,b,h)\) and both reversals. Reflections of the entire configuration in the two coordinate planes through the reference foot and containing a coordinate axis preserve \(A\) as an unoriented line. They put \(P(a)\) in the quadrant \(y,z\ge0\). The other two angles range over the full circle. In each quadrant monotone rational formulas in \(v=\tan(t/2)\in[0,1]\) give the absolute sine and cosine using the first-quadrant angle.

Every surviving box must also allow \(A,B\) and \(C,D\) to be at distance at least \(R\). For any two proposed foot/direction pairs \((x,s),(y,t)\), this requires
\[
 \|x-y\|^2\ge R^2,\qquad ((x-y)\cdot(s\times t))^2\ge R^2\|s\times t\|^2.
\]
Both tests are valid at parallel directions. Exact interval evaluation rejects a box only by a strict violation or by a contact-equation interval missing zero. Children cover both closed halves. The replay exhausts 1,888,444 boxes, including 1,009,758 excluded leaves, with maximum depth 15. The integer square root corrects its initial estimate by integer comparisons. The supplied replay enables a fatal signed-overflow check.

For the single-anchor statement, divide the radius interval into 32 closed intervals and the trace into 40 closed intervals per quadrant. For each radius interval, connect two trace cells unless their distance tests already fail. The checker first verifies that each cell can contain at most one axis, then exhausts all possible four-cliques. All 32 graphs are four-clique-free.

## Preserving two contacts by rotating a component

Choose a global maximizer with the fewest direction classes and, among those, the most contacts. These integer selections are attained. Assume all directions in the selected configuration are distinct. Its contact graph is connected and bridgeless by the [contact-preserving rotation argument](../../classification/contact_graphs/contact_reduction.md).

Suppose removal of two contacting edges disconnects this graph, and their two common normals are parallel to the same unit vector \(n\). The resulting cut has exactly these two crossing edges since the original graph is bridgeless. Rotate one component rigidly about the axis \(\mathbb R n\). For both distinguished pairs the directions remain in \(n^\perp\) and the heights along \(n\) stay fixed. Until a cross-pair becomes parallel, their two contact distances are constant. All old contacts internal to either side persist. Continue toward an angle aligning the directions of one distinguished pair. If some cross-pair becomes parallel while the configuration stays feasible, this contradicts the choice of the fewest direction classes. Otherwise a previously slack cross-pair reaches clearance \(R\) first, contradicting maximal contact count. Feasibility at a limiting angle follows from closedness of the pairwise point-to-point distance inequalities. If all directions there are distinct, continuity ensures a new contact before loss of feasibility. Thus such a two-edge cut is impossible.

## Applying the lemmas to the full contact graph

Use a positive two-connected equilibrium block as in the [baseline support reduction](../../classification/contact_graphs/affine_equilibrium.md). Its exclusion of a four-vertex positive block uses the [density-order reduction](../../supplements/four-axis-equilibrium/tetra_reduction.md) and the [four-axis contradiction](../equilibrium/four-axis-exclusion.md). A degree-two vertex in the positive block either turns, in which case it has foot contacts with both anchors, or the two normals are parallel. The latter is called nonturning. Each nonturning vertex's two block edges must therefore leave the full contact graph connected when removed. In particular a vertex of degree two in the *full* graph cannot be nonturning in the block.

Two common degree-two neighbors of a pair of anchors would both turn. Indeed a nonturn fixes the distance between the anchors at \(2R\). Any common turn would have to be at the midpoint of their unique shortest segment and would have parallel normals. Two nonturns would give two distinct directions at the same intermediate height in the plane of the anchor directions. Both alternatives contradict clearance or the turn assumption. The shared-neighbor exclusion now gives an upper bound of one. The single-anchor exclusion bounds the number of adjacent turning neighbors by three.

The regeneration starts at every inclusion-minimal bridgeless spanning graph and adds every possible edge, up to isomorphism, until a graph permits a positive block and a turning assignment meeting the restrictions. A genuine full graph can always be followed by adding only its own edges. The cut test uses the graph currently being tested. A failed test on a smaller graph still generates its extensions. Once a graph passes, its mandatory edges cover every extension along that search branch. Removing redundant supersets preserves coverage. The resulting table contains 732 spanning subgraphs: 155 with twelve edges, 511 with thirteen, 62 with fourteen and four with fifteen. A larger contact graph can contain several entries.

On the archived 2,748 marked assignments, the new tests leave 645. There is a surviving assignment in 383 of the 516 old graphs when regarded as exact contact graphs. All three eleven-edge graphs lose every assignment. The new full cover is reproduced independently from the initial ear generator. These counts concern maximizing representatives and are separate from the original direction/chirality ledger. [Previous assignments](../contact-cover/turning_assignments.md)

From the repository root run

```sh
python3 research/shared-contacts/replay.py
```
