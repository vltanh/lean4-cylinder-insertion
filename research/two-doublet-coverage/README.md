# Two doublets and five singletons, chirality labels 911 and 947

At minimum clearance \(2\sin(\pi/8)\), neither chirality label 911 nor 947 can occur among nine tangent axes whose direction multiplicities are \((2,2,1,1,1,1,1)\). The conclusion includes equality at the threshold and coplanar triples of the original directions.

| Chirality label | Admissible pair assignments | Group patterns | Orders after projection tests | Orders remaining |
| --- | ---: | ---: | ---: | ---: |
| 911 | 206 | 55 | 6,848 | 0 |
| 947 | 242 | 146 | 8,488 | 0 |

## From seven directions to a finite cover

Rotate each of the seven direction groups rigidly by an arbitrarily small amount. One can make all triples independent while keeping each cross-group clearance above \(153/200\) and keeping its sign fixed. Each doublet retains its original foot separation. Every original packing would therefore give a packing satisfying the relaxed, generic necessary conditions. The projection step enumerates the admissible placements of the two doublets and all 1,743,360 assignments of the 35 determinant signs that pass the three-term Grassmann–Plücker tests after fixing one global sign. The four- and five-group projection tests leave the orders in the table. [Projection proof](projection-proof.md)

For each surviving grouping and order, keep the full frame or select four, five or six groups. Within a selected subset, a doublet can retain its two feet at a weaker lower bound on their separation, or retain either single foot. If just one foot remains on the outer side of a split relation, its endpoint determines the resulting constant sign. These operations preserve every necessary constraint on the reduced frame. The checker permits permutations of equally typed groups, axis reversals, exchanges of the two feet of a doublet, reflection, and reversal of all triple signs. Axis reversals and permutations act on the triple signs by the determinant's alternating rule. The cover checks every one of the surviving orders against the excluded reduced frames. [Cover checker](cover.cpp)

The five-singleton pattern `33333-0000001101` with determinant word 48 illustrates how a single contradiction is reused. Taking that row alone from the certificate table and counting its hits on the projected orders gives 1,686 of the 6,848 orders in class 911 and 2,088 of the 8,488 in class 947. Thus one five-direction obstruction accounts for 3,774 of the 15,336 surviving pattern/order pairs. Coverage from different obstructions can overlap.

## Angular contradictions

The 101 reduced frames have 3 four-direction, 57 five-direction, 19 six-direction and 22 seven-direction entries. Their basic variables describe the angles of the ordered common normals and the feet in each transverse plane. The checker enforces the angular inequalities on spherical triangles, the possible foot sectors, the doublet widths, and the rational upper bounds on facing angles implied by clearance. It adds the split-doublet inequalities to each record. Some records also use the common random hemisphere, strict positive spherical excess, or the shared logarithmic sine equations. The transport area inequality and antipodal matching apply only to the full nine-axis systems. The geometric lemmas and their rational bounds are described in [the three-doublet proof](../three-doublet-hemispheres/README.md), [the area proof](../direction-area/proof.md), and [the shared sine equations](../direction-area/sine_metric.md).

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

The replay requires Python 3, a C++17 compiler and the Z3 shared library. It regenerates the trigonometric bounds, verifies integer Farkas combinations and the angular contradictions, and exhausts the finite cover. These two exclusions use Z3 rational linear arithmetic and the cited geometric arguments. A Lean formalization remains open. [Certificate table](certificates.json)
