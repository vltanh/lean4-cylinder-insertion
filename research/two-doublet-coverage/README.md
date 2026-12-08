# Two doublets and five singletons

The chirality labels in the [certificate table](certificates.json) are impossible at clearance \(2\sin(\pi/8)\) among nine tangent axes with direction multiplicities \((2,2,1,1,1,1,1)\). The conclusion includes equality and coplanar triples of the original directions.

## From seven directions to a finite cover

Rotate each of the seven direction groups rigidly by an arbitrarily small amount. This can make all triples independent while keeping each cross-group clearance above \(153/200\) and keeping its sign fixed. Each doublet retains its original foot separation. Every original packing would therefore give a packing satisfying the relaxed, generic necessary conditions. The projection step enumerates the admissible placements of the two doublets and the determinant sign assignments that pass the three-term Grassmann–Plücker tests modulo global reversal. It then filters these assignments using the four- and five-group projection tests. [Projection proof](projection-proof.md)

For each surviving grouping and order, keep the full frame or select four, five or six groups. Within a selected subset, a doublet can retain its two feet at a weaker lower bound on their separation, or retain either single foot. If just one foot remains on the outer side of a split relation, its endpoint determines the resulting constant sign. These operations preserve every necessary constraint on the reduced frame. The checker permits permutations of equally typed groups, axis reversals, exchanges of the two feet of a doublet, reflection, and reversal of all triple signs. Axis reversals and permutations act on the triple signs by the determinant's alternating rule. The cover checks every one of the surviving orders against the excluded reduced frames. [Cover checker](cover.cpp)

The five-singleton pattern `33333-0000001101` with determinant word 48 alone excludes 56,057 of the 187,072 surviving group-and-order assignments across the nine certified labels. The counts for labels 17, 117, 232, 394, 767, 885, 895, 911 and 947 are respectively 741, 8,838, 6,281, 8,763, 6,039, 13,978, 7,643, 1,686 and 2,088. Each assignment is counted once even when it has several occurrences of this pattern. Different patterns may cover the same assignment. [Certificate table](certificates.json) The central five-singleton obstruction has a separate proof by 25 positive integer sums. [Integer proof](five_singletons.md)

## Angular contradictions

The basic variables of the reduced frames describe the angles of the ordered common normals and the feet in each transverse plane. The checker enforces the angular inequalities on spherical triangles, the possible foot sectors, the doublet widths, and the rational upper bounds on facing angles implied by clearance. The certificate options specify which systems use the split-doublet inequalities, the common random hemisphere, strict spherical excess, the shared logarithmic sine equations, or side ordering. The transport area inequality and antipodal matching apply only to the full nine-axis systems. [Three-doublet proof](../three-doublet-hemispheres/README.md) · [Area proof](../direction-area/proof.md) · [Shared sine equations](../direction-area/sine_metric.md)

For the side-order records introduce one minor-arc length \(s_{ij}\in(0,180^\circ)\) for each pair of directions. In any triangle of three independent unit vectors, the sides satisfy the strict triangle inequalities and their sum is less than \(360^\circ\). The latter follows by applying the triangle inequality with one vertex replaced by its antipode. Every two interior angles have the same ordering as their opposite sides. For example, the spherical half-angle identities give
\[
 \frac{\tan(A/2)}{\tan(B/2)}
 =\frac{\sin(p-b)}{\sin(p-a)},\qquad p=(a+b+c)/2 .
\]
The sign of \(\sin(p-b)-\sin(p-a)=2\cos(c/2)\sin((a-b)/2)\) is the sign of \(a-b\). Replacing the vertex at angle \(A\) by its antipode keeps \(A,a\) and supplements \(B,b\). Thus the checker can also compare \(A\) against \(180^\circ-B\) and \(a\) against \(180^\circ-b\). The same side variable must obey the ordering in every incident triangle. [Side and angle inequalities](side_order.py)

For chirality label 895 the final seven-direction record also uses a parallel replacement. At a pivot, two trial tangent lines at prescribed offsets of 45 or 90 degrees form a parallel triple with the pivot. The known triple exclusion forces one or more of the other axes to block those trial lines. The checker imposes the resulting sign and separation inequalities. [Parallel replacement proof](../direction-area/parallel_replacement.md)

The determinant magnitude records strengthen the shared sine equations. Write \([ijk]=\det(u_i,u_j,u_k)\) and \(D_{ijk}=-16\log_2|[ijk]|\). For an ordered four-set \(q_0,q_1,q_2,q_3\), expanding its vector dependence against \(u_i\times u_j\) gives
\[
 \sum_{t=0}^3(-1)^t[ijq_t]\,[q_0\cdots\widehat{q_t}\cdots q_3]=0 .
\]
Delete structurally zero terms from repeated indices. The determinant word supplies the remaining signs. The sum of the positive magnitudes equals the sum of the negative magnitudes. If one side has a single term, its magnitude strictly exceeds each term on the other side. More generally, for a term of magnitude \(x\) and an opposite side with \(r\) terms, some opposite term has magnitude at least \(x/r\). The negative base-two logarithm of each product, scaled by 16, is the sum of two shared \(D\) variables. In those variables the singleton comparison reverses, while the second comparison adds at most 16 for \(r=2\) and 26 for \(r=3\), since \(3^{16}<2^{26}\). These bounds are rational linear inequalities with finite choices. [Determinant magnitude checker](pluecker_metric.py)

The half-side records couple triangles through their common half-sides. Writing the tangent squared of a half-side as a quotient of products of four half-excess sines gives a linear identity among their logarithms. Some difficult records split the shortest allowed sector list for a foot. The checker verifies that the separate clauses reproduce the complete original disjunction and proves every alternative impossible. [Half-side identities](../direction-area/half_side.md) · [Sector checker](sector_split.py)

From the repository root, run

```sh
python3 research/two-doublet-coverage/replay.py --workers 4
```

The replay regenerates the trigonometric bounds, verifies integer Farkas combinations and angular contradictions, and exhausts the finite cover. The exclusions use Z3 rational linear arithmetic and the cited geometric arguments. [Replay requirements](../../README.md#checking-the-results) · [Certificate table](certificates.json)
