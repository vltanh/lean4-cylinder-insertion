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
