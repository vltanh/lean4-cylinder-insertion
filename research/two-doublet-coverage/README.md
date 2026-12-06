# Two doublets and five singletons, chirality labels 911 and 947

At minimum clearance \(2\sin(\pi/8)\), neither chirality label 911 nor 947 can occur among nine tangent axes whose direction multiplicities are \((2,2,1,1,1,1,1)\). The conclusion includes equality at the threshold and coplanar triples of the original directions.

## From seven directions to a finite cover

Rotate each of the seven direction groups rigidly by an arbitrarily small amount. This can make all triples independent while keeping each cross-group clearance above \(153/200\) and keeping its sign fixed. Each doublet retains its original foot separation. Every original packing would therefore give a packing satisfying the relaxed, generic necessary conditions. The projection step enumerates the admissible placements of the two doublets and the determinant sign assignments that pass the three-term Grassmann–Plücker tests modulo global reversal. It then filters these assignments using the four- and five-group projection tests. [Projection proof](projection-proof.md)

For each surviving grouping and order, keep the full frame or select four, five or six groups. Within a selected subset, a doublet can retain its two feet at a weaker lower bound on their separation, or retain either single foot. If just one foot remains on the outer side of a split relation, its endpoint determines the resulting constant sign. These operations preserve every necessary constraint on the reduced frame. The checker permits permutations of equally typed groups, axis reversals, exchanges of the two feet of a doublet, reflection, and reversal of all triple signs. Axis reversals and permutations act on the triple signs by the determinant's alternating rule. The cover checks every one of the surviving orders against the excluded reduced frames. [Cover checker](cover.cpp)

For example, the five-singleton pattern `33333-0000001101` with determinant word 48 rules out restrictions of projected orders in both classes. A projected order can contain several certified obstructions.

## Angular contradictions

The basic variables of the reduced frames describe the angles of the ordered common normals and the feet in each transverse plane. The checker enforces the angular inequalities on spherical triangles, the possible foot sectors, the doublet widths, and the rational upper bounds on facing angles implied by clearance. The certificate options specify which systems use the split-doublet inequalities, the common random hemisphere, strict spherical excess, the shared logarithmic sine equations, or side ordering. The transport area inequality and antipodal matching apply only to the full nine-axis systems. [Three-doublet proof](../three-doublet-hemispheres/README.md) · [Area proof](../direction-area/proof.md) · [Shared sine equations](../direction-area/sine_metric.md)

For the side-order records introduce one minor-arc length \(s_{ij}\in(0,180^\circ)\) for each pair of directions. In any triangle of three independent unit vectors, the sides satisfy the strict triangle inequalities and their sum is less than \(360^\circ\). The latter follows by applying the triangle inequality with one vertex replaced by its antipode. Every two interior angles have the same ordering as their opposite sides. For example, the spherical half-angle identities give
\[
 \frac{\tan(A/2)}{\tan(B/2)}
 =\frac{\sin(p-b)}{\sin(p-a)},\qquad p=(a+b+c)/2 .
\]
The sign of \(\sin(p-b)-\sin(p-a)=2\cos(c/2)\sin((a-b)/2)\) is the sign of \(a-b\). Replacing the vertex at angle \(A\) by its antipode keeps \(A,a\) and supplements \(B,b\). Thus the checker can also compare \(A\) against \(180^\circ-B\) and \(a\) against \(180^\circ-b\). The same side variable must obey the ordering in every incident triangle. [Side and angle inequalities](side_order.py)

From the repository root, run

```sh
python3 research/two-doublet-coverage/replay.py --workers 4
```

The replay regenerates the trigonometric bounds, verifies integer Farkas combinations and angular contradictions, and exhausts the finite cover. The exclusions use Z3 rational linear arithmetic and the cited geometric arguments. [Replay requirements](../../README.md#checking-the-results) · [Certificate table](certificates.json)
