# Three-doublet sign cells from simultaneous splitting

At $d=\sqrt{2-\sqrt2}$ the sign classes listed in `certificates.json` are impossible for the direction multiplicities $(2,2,2,1,1,1)$. Each exclusion covers all placements of the doublets and all direction orders. Run the command below at the repository root with Python 3.10+, a C++17 compiler and libz3.

```sh
python3 research/reflected-doublet-cells/replay.py --workers 4
```

The replay recomputes the projection obstructions used by the [three-doublet transfer](../three-doublet-transfer/README.md), checks the angular systems with rational linear arithmetic, and verifies the restriction witnesses for all surviving determinant words. It regenerates the primary sign representatives, enumerates the grouped shapes for the listed labels, and checks all 11,904 candidate determinant words. The projection inputs come from the existing transfer archive. As in the existing transfer proof, a restriction may retain both feet with a weaker width bound or retain a single endpoint.

## Choosing reflected distances inside the doublets

An original counterexample could first undergo independent small rigid rotations of its six groups, leaving the three doublet widths fixed. Choose all cross-class clearances strictly above $7653/10000$, all direction triples independent and all cross-class reflected distances different from $3/4$. The strict margin $d>7653/10000$ permits these choices. The reflected equality has empty interior: rotating a group about its own direction varies the common-normal projection of each foot through an interval. The signed clearances across different groups persist.

Fix a cooriented parallel pair with direction $u$ and feet $p,q$. Its width is the smaller central angle $\gamma$. The vectors $p-q,p+q$ are orthogonal and have respective squared norms $2(1-\cos\gamma)$ and $2(1+\cos\gamma)$. Take any unit $n$ in $u^\perp$. Leave the first line fixed. Replace the second direction by $u\cos t+(n\times u)\sin t$, taking as foot the normalized projection of $q$ on its new perpendicular plane. The common normal is exactly $n$ for positive small $t$. Its direct and reflected distances tend respectively to $|(p-q)\cdot n|$ and $|(p+q)\cdot n|$.

* Taking $n$ along $p-q$ gives direct clearance above $153/200$ and reflected clearance below $3/4$.
* If $50^\circ\le\gamma\le130^\circ$, select $n$ to give *both* distances strictly above these two thresholds. With $c=\cos\gamma$, the exact condition is
  $$
  \frac{(153/200)^2}{2(1-c)}+\frac{(3/4)^2}{2(1+c)}<1.
  $$
  Here $|c|\le\sin40^\circ<0.644$. The left side is convex on this interval, and the verifier checks the two rational endpoints.

These choices are independent across the doublets. Splitting them simultaneously produces nine distinct directions. For all sufficiently small positive tilts the outside reflected signs are unchanged and the direct distances exceed $153/200$. Define a Boolean edge for each reflected distance below $3/4$. In the chosen split, internal doublet edges appear exactly when the width falls outside $[50^\circ,130^\circ]$. Their status follows directly from the angular variables of the unsplit groups.

Every four of the nine axes then contain an edge. Any two nonadjacent vertices have at most four common nonneighbors. The reflected graph has between 11 and 34 edges and a matching from the nine axes to their reflected copy. In the strongest tests Hall's condition is imposed on independent sets of at most three vertices. Applying the upper bound of 34 also to the split where all internal pairs are edges gives at least two compatible cross-group pairs. The existing seven-line and rotation-kernel proofs give these graph constraints. [Four-antipodal proof](../four-antipodal/proof.md)

## Signed heights of a reflected pair

Write $A=h_{\mathrm{high}}$ and $B=-h_{\mathrm{low}}$ in degrees, where the original signed crossing specifies which endpoint is high. On a skew pair the direct clearance is $\sin A+\sin B$ and the reflected distance is $|\sin A-\sin B|$. A conflict therefore forces $A,B>0.4^\circ$ and $|A-B|<77^\circ$. The first bound follows from $2\min(\sin A,\sin B)>153/200-3/4$. For the second, at given $t=|A-B|$, the difference of the positive sines is at least $1-\cos t$. Rational sine bounds at ten-degree knots also exclude rectangles on which $|\sin A-\sin B|>3/4$.

For a compatible pair one of the sines exceeds the absolute value of the other by at least $3/4$. If $A$ is the winning angle then $|B|\le15^\circ$ and $A-|B|\ge48^\circ$, with the symmetric condition when $B$ wins. This uses $\sin 15^\circ>1/4$, $\sin48^\circ<3/4$, and $\sin A-\sin|B|\le\sin(A-|B|)$. The angular solver reuses each Boolean edge in every applicable graph constraint. Flags I, J, V and W in the archive add successively the four-vertex, common-neighbor, edge-count and Hall restrictions defined in `split_graph.py`.

## One short pair of feet

Flag Q uses the [joint foot-distance and direction-angle certificate](../foot-distance-kernel/check_foot_kernel.py). In every nine-axis packing at clearance $7653/10000$ there is a pair with $p\cdot q>1/2$ and acute direction angle less than $41^\circ$. For an internal pair this requires doublet width below $60^\circ$. On a cross-class pair let $n$ be the oriented common normal and let $h_p,h_q$ be the two signed latitudes with respect to $n$. Let $\tau_p$ be the sign of $p\cdot(u_p\times n)$ and define $\tau_q$ in the same manner. Each sign is read by locating the foot azimuth on one side of the common-normal ray. Then
$$
 p\cdot q=\sin h_p\sin h_q+(u_p\cdot u_q)\tau_p\tau_q\cos h_p\cos h_q.
$$
The first term is at most $1-153/200<1/2$, since the two signed projections differ by at least $153/200$. Thus $u_p\cdot u_q$ is positive exactly when the transverse signs agree. Neither transverse component vanishes. The spherical angle between the feet is at least $|h_p-h_q|$, giving the additional strict bound $|h_p-h_q|<60^\circ$. The checker takes the disjunction over all 36 candidate pairs and keeps the side angle in the same directed frame used by the spherical triangle comparisons. Q is allowed only on a full nine-axis angular system.

## Centering a wide doublet

Write a doublet's feet as $C+S,C-S$. Then $C\perp S$, $a=\|S\|=\sin(\gamma/2)$, and $\|C\|=\cos(\gamma/2)$. Its centered antipodal pair has the same direction and feet $\pm S/a$. In a cross-class projection denote by $c_i,s_i$ the scalar projections of $C_i,S_i$ on the common unit normal.

Suppose two doublets both have width at least $140^\circ$. Then each $a_i>0.9388$ and $|c_i-c_j|\le2\cos70^\circ<0.7653$. The four projected clearances $|(c_i-c_j)\pm s_i\pm s_j|\ge0.7653$ imply
$$
 \big||s_i|-|s_j|\big|\ \ge\ 0.7653+|c_i-c_j|.
$$
Indeed for each $T=s_i+s_j,s_i-s_j$ the smaller of $|(c_i-c_j)\pm T|$ is the difference of the two absolute values in absolute value. The alternative $|c_i-c_j|\ge0.7653+|T|$ is impossible.

Let $s_H,s_L$ designate the larger and smaller absolute projections. Then $s_L\le 1-0.7653$, so the corrected absolute gap satisfies
$$
 s_H/a_H-s_L/a_L\ \ge\ 0.7653-(1/a_L-1)(1-0.7653)\ >\ 3/4.
$$
This proves that any set of doublets of width at least $140^\circ$ can be centered simultaneously while retaining mutual clearance $3/4$. In particular at most three such distinct direction classes can occur in any sphere-tangent packing of clearance at least $0.7653$, by the four-antipodal theorem.

On a straddled pair the ordering of the original four signed projections already implies the same gap inequality with the *outer* doublet playing $H$. Thus only the inner doublet needs the width bound in this case.

For a centered candidate and a fixed original line from another class, write $b$ for the latter's signed projection. If the centered class was outer on this edge, the original constraints give $|s|\ge0.7653+|b-c|$. Whenever $bc\le0$, this implies $|s|/a\ge0.7653+|b|$ and the corrected line and its antipode both clear the original and its antipode. If the other endpoint is outside the interval of the doublet projections, then $|b-c|\ge0.7653+|s|$. For a wide doublet and $bc\ge0$, its $|c|<0.7653$ gives $|b|\ge0.7653+|s|$. The same normalization bound as above leaves $|b|-|s|/a>3/4$. The sign of $c$ equals the sign of the sum of the two original signed angular heights, because sine is strictly increasing on the latitude interval and odd.

The additional angular clauses select four distinct groups, each represented by an original axis and its antipode or a centered pair. At least one of their six cross-pairs must fail the $3/4$ bound. Flags A and Y test all such choices. A uses the simpler wide-group version at $153/200$ and $141^\circ$. Y uses the role-dependent version at $7653/10000$ and $140^\circ$. Both thresholds lie strictly below the original $d$. Groups remain at their actual widths through the initial generic rotation.

## Comparing sides and angles in a spherical triangle

Let $A,B,C$ be angles and $a,b,c$ their opposite sides, in degrees. The bounds
$$
 C-|180-A-B|\le c\le C+|A-B|
$$
hold together with their cyclic permutations. To verify them, compare two unit vectors at colatitudes $A,180-B$ whose longitudes differ by $c$. Their dot product is $-\cos A\cos B+\sin A\sin B\cos c=\cos C$. At longitude difference zero their separation is $|180-A-B|$. Rotating one of them through longitude $c$ moves it through spherical distance at most $c$, proving the first inequality. At longitude difference $180$ their separation is $180-|A-B|$. Rotating it back to $c$ costs at most $180-c$, proving the second. Applying the same bounds to the polar triangle exchanges the angles with the supplements of the sides. Flag Z imposes these linear disjunctions on the shared side and normal-angle variables.

Flag x also tests the magnitude of the corrected projection. Write the original foot azimuths as $a_0,a_1$ in the transverse circle. The direction of $p_0-p_1$ is perpendicular to the azimuth $(a_0+a_1)/2$, up to sign. If $z$ is a common-normal ray, put $t=\operatorname{dist}((a_0+a_1)/2-z,180\mathbb Z)$ in degrees. Its value lies in $[0,90]$ and $|\widehat S\cdot n|=\sin t$. The code enumerates the linear pieces of this folded angle, including all endpoints. For a fixed original foot with signed height $h$, its absolute projection is $\sin |h|$. A failed comparison requires $|\sin t-\sin |h||<3/4$. Rational sine enclosures at five-degree knots eliminate rectangles that violate this necessary condition.

## The spanning factor on the reflected graph

In the split configuration the reflected-conflict graph contains a triangle and three disjoint edges covering the nine vertices by the [spanning factor theorem](../reflected-templates/README.md#one-common-spanning-factor). Flag f checks that condition on the same graph as the chosen split mode. For each even four-set or six-set the checker pairs its first vertex with every possible partner and recursively tests the rest. It then checks every triangle and the complementary six-set.

## Moving a fourth antipodal pair

Suppose three corrected pairs satisfy the pairwise width or straddling tests above. Along any fourth direction $v$, seek a new antipodal pair of feet; its azimuth can be freely chosen on the transverse circle modulo $180^\circ$. For each corrected pair $i$, compute the angle $h_i$ of its absolute projection, as for flag x. If $h_i$ is small and the trial azimuth is within $r_i$ of the common-normal ray in the fourth transverse circle, one can guarantee clearance $3/4$ on that pair whenever $\cos r_i-\sin h_i>3/4$. If $h_i$ is large, take the center perpendicular to the normal ray instead, with $\sin h_i-\sin r_i>3/4$. Flag a certifies lower bounds on those radii at integer angle knots with rational sine enclosures. For each choice of the high or low case it lifts the three allowed arcs to real intervals, trying nearby multiples of $180^\circ$. If their intervals pairwise meet they share a point, supplying a fourth antipodal pair and contradicting the [four-antipodal theorem](../four-antipodal/proof.md). This tests whole arcs of fourth feet using only linear comparisons.

## The spherical metric on the feet

Flag d introduces a shared spherical distance $D_{pq}$ in degrees for each pair of tangency feet. A parallel pair has the smaller of the two arcs between its stored azimuths. The chord bound gives $D_{pq}>44^\circ$ after perturbation. For a skew pair with common-normal signed latitudes $h\ge l$, projection to latitude gives $D_{pq}\ge h-l$. Passage through either pole gives $D_{pq}\le180-|h+l|$. On every triple the three distances satisfy the ordinary triangle inequalities and sum to at most $360^\circ$, using the triangle inequality with the middle vertex replaced by its antipode. On all nine feet the [closest-pair certificate](../foot-distance-kernel/README.md) gives at least one $D_{pq}<59^\circ$ at clearance $7653/10000$, since the maximum foot dot product exceeds $13/25$.

Flag k uses two further [closest-pair certificates](../foot-distance-kernel/README.md). Every nine-axis packing at clearance $7653/10000$ has a closest foot pair with dot product above $533/1000$ (file `close-533.json`). For a parallel closest pair the dot product is above $27/50$ (file `parallel-54.json`). A parallel candidate for the closest pair therefore needs angular width below $57.4^\circ$. A skew candidate has latitude difference below $57.8^\circ$ and acute direction angle below $37.3^\circ$, using the same relative-bearing formula as flag Q. The verifier checks the three trigonometric rounding bounds with rational arithmetic.

Flag u uses the global [closest-pair certificate at 27/50](../foot-distance-kernel/close-54.json). Both parallel and skew closest pairs have foot angle below 57.32 degrees at clearance 7653/10000. A skew closest pair has acute direction angle below 36.48 degrees. The verifier checks both outward roundings by rational sine enclosures and applies the bounds to the same pair.
