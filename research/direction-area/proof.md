# A lower bound on the spherical area of the directions

Let nine tangent axes have pairwise clearance at least \(d=2\sin(\pi/8)\). Orient their directions \(u_1,\ldots,u_9\) into any common open hemisphere. For \(k=6,7,8,9\), let \(A_k\) be the smallest spherical area of the geodesic convex hull of any \(k\) labeled directions. Count a repeated direction once for each axis at that direction. A hull contained in a great circle has area zero. Then

\[
 A_6+A_7+A_8+A_9\ \ge\ \pi/4,\qquad A_9>\pi/16.
\]

The hypotheses allow equality of pair clearances and parallel axes. Each possible hemispherical choice of orientations gives its own inequality.

## From clearance to a polygon of directions

Write \(p_i\) for the unit foot of axis \(i\) and \(m_i=p_i\times u_i\). For unequal directions, let \(h_{ij}\) be the unit initial tangent of the minor arc from \(u_i\) to \(u_j\). The signed common-normal distance is \(m_i\cdot h_{ij}+m_j\cdot h_{ji}\). Parallel transport from \(u_j\) to \(u_i\) takes \(h_{ji}\) to \(-h_{ij}\). Therefore the difference between the two moments after transport has norm at least \(d\). If the two directions coincide this norm is their foot chord and equals their clearance. Thus the circular distance of the two compared moments is always at least \(\alpha=2\arcsin(d/2)=\pi/4\).

Put \(H=\operatorname{conv}(u_1,\ldots,u_9)\). A zero-area hull is impossible. Indeed, transport all moments to any \(b\in H\). When \(H\) is contained in a great circle, every geodesic triangle in it has zero holonomy, so the nine transported moments would have pairwise circular separation at least \(\pi/4\). Their nine successive gaps sum to \(2\pi\).

If \(|H|\ge\pi/4\), the first result follows immediately. Suppose \(|H|<\pi/4\). Choose \(b\) in the interior of \(H\). Transport each moment to \(T_b S^2\) along the short arc and order the transported moments cyclically. Let \(g_i\) be the successive oriented gaps, with \(\sum_i g_i=2\pi\). Join the corresponding directions in this cyclic order by their minor geodesics, allowing a constant edge when two directions coincide. Orient the comparison of transports consistently. By spherical holonomy the gap after direct transport on an edge is represented modulo \(2\pi\) by \(g_i+E_i\), where \(E_i\) is the oriented area of its fan triangle with apex \(b\), with one common sign convention. This identity also holds for a zero-area triangle. Each \(|E_i|\le |H|<\alpha\), so \(g_i+E_i>-\alpha\). Since its distance from \(2\pi\mathbb Z\) is at least \(\alpha\), we have \(g_i+E_i\ge\alpha\). Consequently the absolute signed area of the nine-edge polygon satisfies

\[
 \left|\sum_i E_i\right|\ge 9\alpha-2\pi=\pi/4.
\]

The [spherical transport argument](../../classification/geometry/transport/spherical_transport.md) derives the same moment comparison. The next bound controls its signed area for every possible cyclic order.

## Bounding the winding number

Gnomonically project the common open hemisphere to a plane. Geodesic segments become straight segments and geodesic convex hulls become ordinary convex hulls. At almost every point \(x\) let \(w(x)\) be the planar winding number of the polygon about \(x\). The signed indicator functions of the fan triangles sum to this winding number, up to one global sign, since the internal fan edges cancel. Integrating with spherical area measure gives \(\left|\sum_i E_i\right|\le\int |w(x)|\,dA\).

For a generic line through \(x\), let \(k\) vertices lie on one side, counted with multiplicity. Each crossing of this line from the first side to the second uses a distinct occurrence of a first-side vertex. There are at most \(\min(k,9-k)\) crossings in each direction, because the closed polygon has equally many transitions each way. The oriented crossing count along one half of the line is \(\pm w(x)\). Hence \(|w(x)|\le\min(k,9-k)\le4\).

If \(x\) lies outside the hull of a selected \(10-r\) vertices, strict separation supplies a line through \(x\) having at most \(r-1\) occurrences on one side. A sufficiently small rotation avoids vertices. Therefore \(\{|w|\ge r\}\) lies, up to an area-zero set, in every hull formed from \(10-r\) directions. The layer sum gives

\[
 \int |w(x)|\,dA=\sum_{r=1}^{4}|\{|w|\ge r\}|
 \le A_9+A_8+A_7+A_6.
\]

Finally \(H\) of positive area has at least three extreme points. Some extreme point occurs at most three times. Delete all its occurrences and enough further labels to retain six. The remaining hull loses a triangle of positive area at that extreme point, so \(A_6<A_9\). The asserted strict inequality follows.

## Using the auxiliary clearance

At the repository's rational threshold \(s=153/200\), the same argument gives a strict lower bound of 44 degrees in spherical-excess units on \(A_6+A_7+A_8+A_9\). Indeed \(\alpha=2\arcsin(s/2)>44.9^\circ\), so \(9\alpha-360^\circ>44.1^\circ\). For the first comparison, set \(x=(449/20)(22/7)/180=4939/12600\). The rational upper bound \(x-x^3/6+x^5/120<153/400\) bounds \(\sin(22.45^\circ)\) from above using \(\pi<22/7\). If \(|H|\ge\alpha\) the desired 44-degree inequality also follows immediately. This finite test may thus be applied after a perturbation preserving clearance \(s\).

For a generic determinant word, supporting oriented edges of a hull are precisely the pairs seeing every other retained vertex on the positive side. Its area in degree units is the sum of the hull's interior angles minus \(180(h-2)\), where \(h\) is its number of vertices. Each interior angle is linear in the transverse ray coordinates used by the angular checker. `hull_cuts.py` emits these inequalities for all hemispherical reorientations and all retained subsets. The test is necessary for feasibility and does not settle the nine-axis insertion question by itself.

## Convex boundary cycles by chirality

There is a separate discrete calculation for directions that, with the selected orientations, are the nine vertices of a strictly convex spherical polygon in an open hemisphere. A boundary cycle of eight or nine directions cannot have all clearances of the same sign. In fact, if \(\delta_i\) are the exterior turns, the signed clearance sum in absolute value is at most \(2\sum_i \sin(\delta_i/2)\). This follows by grouping the incident outgoing tangents at each vertex in the common-normal distance formula above. The turn sum is \(2\pi-\operatorname{area}<2\pi\), so concavity of sine bounds the average clearance strictly below \(2\sin(\pi/k)\) on a \(k\)-cycle. The bound applies after deleting any one vertex from a strictly convex nonagon. The signed-cycle lemma already appears in the archived spherical transport argument.

Fix the canonical labeling of each chirality graph. There are \(8!/2=20{,}160\) unoriented circular boundary orders on nine labels, and \(2^8=256\) vertex-switch choices modulo a common reversal. These are labeled relative placements. The count retains equalities under automorphisms of a chirality graph. On the full rim, its nine edge switches have even parity and their first eight bits determine the ninth. Exactly one choice makes the nine rim signs constant. After omitting one vertex, its eight-edge boundary has seven rim edges and one shortcut. If the parity of its eight edge signs is odd, neither constant signing is possible. If the parity is even, either constant sign fixes the switches on the seven retained rim edges. The two remaining rim switches must give even total parity, which leaves two possibilities. The program takes the union over the full rim and all nine deletions. An overlap contributes only once.

Among the 1,018 all-skew chirality IDs open in the baseline, this excludes **249,849,248 of 5,253,857,280** labeled signed boundary orders with all nine directions strictly convex. Every ID has excluded orders and surviving orders. For class 874 the count is 231,840 of 5,160,960. In the fixed signing with its exceptional negative triangle, that triangle must occupy three consecutive vertices of the nonagon. Otherwise a deletion of at most one exceptional vertex leaves a positive boundary of size at least eight.

```
g++ -O3 -std=c++17 research/direction-area/convex_census.cpp -o /tmp/convex-census
/tmp/convex-census classification/chirality/mirror-classes.txt > /tmp/convex-census.csv
cmp /tmp/convex-census.csv research/direction-area/convex_census.csv
python3 research/direction-area/hull_cuts.py 122333 98510 > /tmp/area-cuts.smt2
```

If only the GitHub checkpoint is present, compile `checkpoint/enumerate_chiralities.cpp` with the same flags and pass its `--up-to-reflection` output file to the census program in place of `mirror-classes.txt`.

## A separate joint bound on a split doublet

Suppose the two members of a parallel group project to opposite sides of a neighboring foot along the common normal. Let \(A,B\) be the angular distances of the two outer feet from their respective favorable, opposite normals. Give the middle foot a signed scalar projection \(y\). The two clearances imply \(\cos A-y\ge s\) and \(y+\cos B\ge s\). Hence

\[
 \cos A+\cos B\ge 2s=1.53.
\]

The same inequality holds for either choice of a middle foot if the neighboring group is a doublet. It is independent of that neighbor's foot phase.

`split_caps.py` enumerates unit-degree boxes for \(A,B\). It evaluates upper bounds on both cosines at the lower endpoints and discards a box only when their sum is below 1.53. Both angles must be below 90 degrees since each cosine is at most 1 and the required sum exceeds 1. Every allowed pair thus belongs to one of the closed boxes used. On the retained boxes, the upper endpoints bound each weighted sum \(kA+lB\), with \(k,l\ge 0\). The module translates the resulting inequalities into the folded-angle variables of the angular checker. Its cosine enclosures use the rational lower bound \(3.14159<\pi\), monotonicity of cosine and the alternating Taylor bound through degree 16.

## Exact obstruction to deciding class 874 by these inequalities

The [rational angle assignment](874_angles.json) for determinant word zero uses tenths of a millionth of a degree. All 36 signed differences of sines of the folded foot angles exceed **0.766**, above the true target. All 84 triangles satisfy the strict spherical excess and supplement inequalities. Across all 37 hemispherical orientations, the smallest value of \(A_6+A_7+A_8+A_9\) given by the hull-angle formulas is exactly 138.1712792 degrees. The permutation \((2,3,0,1,5,7,8,4,6)\), in image-list notation, matches all nine feet to their negatives with every matched sum of projections strictly below 0.765 in absolute value. A single distribution on 39 cut lists also gives all 72 transverse angular gaps. Each list obeys the rank-two Grassmann–Plücker tests on the projected directions and is a valid circle cut at every vertex. The nonnegative masses sum to 180 degrees, and the sum belonging to each gap equals its specified width exactly. Thus the actual pairwise sine comparisons, the shared normal-cut relaxation, the antipodal matching test and the four hull-area bounds jointly admit this word in the angular relaxation.

There is a direct proof these particular angles cannot be realized. Write \(s_{ij}\) for the minor angular distance between directions \(i\) and \(j\). Larger opposite angles have larger opposite sides in a nondegenerate spherical triangle. In triangle 012 the specified comparisons give \(s_{01}<s_{12}\). In triangle 125 they give \(s_{12}<s_{15}\), and in triangle 015 they give \(s_{15}<s_{01}\). The contradiction concerns this angle assignment. The determinant word could have other assignments.

Run `python3 research/direction-area/verify874.py` to replay the entire computation with rational arithmetic. No optimization software is needed. For the sine bounds the verifier uses alternating Taylor remainders below \(\pi/2\), rational bounds on \(\pi\), and the Lipschitz bound \(|\sin u-\sin v|\le|u-v|\).
