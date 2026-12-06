# A weighted projection bound on a direction box

For each pair \(i<j\), write \(w_{ij}=u_i\times u_j\) and choose a prescribed crossing sign \(\sigma_{ij}\). A packing at clearance \(\delta\) must satisfy

\[
\sigma_{ij}(p_i-p_j)\cdot w_{ij}\ge\delta\lVert w_{ij}\rVert.
\]

For a parallel pair both sides vanish, so the inequality still holds as a necessary condition. Multiply by nonnegative weights \(\lambda_{ij}\) and sum. The coefficient \(A_i\) of each foot accumulates \(\lambda_{ij}\sigma_{ij}w_{ij}\) at the first endpoint and its negative at the second. Then

\[
\delta\sum_{i<j}\lambda_{ij}\lVert w_{ij}\rVert
  \le \sum_i p_i\cdot A_i \le \sum_i\lVert A_i\rVert.
\]

The norm bound applies to every foot in the closed transverse unit disk. Using the unnormalized common normals avoids division by a cross product.

Suppose the oriented unit directions are within Euclidean distance \(\epsilon\) of reference directions \(u_i^0\). Then \(\lVert w_{ij}-w_{ij}^0\rVert\le 2\epsilon\), by bilinearity of the cross product and the unit norms. Therefore the left side can decrease by at most \(2\delta\epsilon\sum\lambda_{ij}\), and the right side can increase by at most \(4\epsilon\sum\lambda_{ij}\), since each pair affects the coefficients at both endpoints. A strict reverse inequality after subtracting this total allowance excludes the closed direction box.

The [weights](dual_weights.json) are indexed by pairs in lexicographic order. Their reference directions and prescribed signs come from the [rational packing](nine.json). With radius \(1/5000\), the checker finds a strictly positive margin at clearance \(153/200\), using only rational operations and integer square roots. The exclusion applies with the reference crossing signs. The [foot-circle search](directions.md) covers arbitrary signs in a smaller direction box.

Run `python3 research/packing-witness/check_dual.py` from the repository root.
