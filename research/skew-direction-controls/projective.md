# Signed line clearance over projective families of directions

For every one of the 1,018 open all-skew sign labels, take either the integer tuple or the signed conic tuple in the [direction catalogue](skew-directions.json). Apply an arbitrary invertible real linear transformation to its nine oriented directions and renormalize them. For every choice of nine unit-sphere tangency feet with the prescribed crossing signs, the minimum line distance is below $0.729$ for the integer tuples and below $0.74$ for the conic tuples. Each of the nine original oriented unit directions can also move independently through a chord of length $1/650000$ before the common projective transformation. Throughout these open neighborhoods the minimum line distance is still below $0.7653$. These two families per label cover only part of each primary cell.

### A uniform dual inequality

Write $a_i$ for the input directions, $n_{ij}=a_i\times a_j$ and $s_{ij}$ for the symmetric crossing signs. Use nonnegative edge weights $c_{ij}$. The signed load at vertex $i$ is
$$
b_i=\sum_{j\ne i}c_{ij}s_{ij}(a_i\times a_j).
$$
If the directions are $A a_i$ with $A$ invertible, their unnormalized common normals are $L n_{ij}$, where $L=\det(A)A^{-T}$. Normalizing individual directions has no effect on the signed distance inequality. With $p_i$ the tangency feet and $D$ the minimum line distance, summing the weighted signed inequalities gives
$$
D\sum_{i<j}c_{ij}\lVert L n_{ij}\rVert
\le \sum_i p_i\cdot L b_i
\le \sum_i\lVert L b_i\rVert .
$$

To bound this ratio simultaneously for all $A$, take any vector $t$ and set
$$P(t)=\sum_i|b_i\cdot t|,\qquad Q(t)=\sum_{i<j}c_{ij}|n_{ij}\cdot t|.$$
On each cone cut out by the planes $n_{ij}\cdot t=0$ of the positively weighted edges, $Q$ is linear and $P$ is convex and positively homogeneous. The normals span $\mathbb R^3$ in every certificate, so the full-dimensional cones are pointed. Each extreme ray is orthogonal to two independent normals. The [checker](check_projective.py) checks their pairwise cross products and evaluates both sums in integers. Antipodal rays have equal values. An inequality $P\le qQ$ on these rays extends to every cone by subadditivity and linearity, including all boundaries.

For any vector $v$, the spherical average of $|v\cdot x|$ over unit $x$ is $\lVert v\rVert/2$. Integrate the scalar inequality at $t=L^T x$ to obtain $\sum_i\lVert Lb_i\rVert\le q\sum_{i<j}c_{ij}\lVert L n_{ij}\rVert$. The denominator is positive for every invertible $L$. This proves the claimed bound over the entire orbit, with arbitrary tangency feet.

### Independent perturbations before the common transformation

Write $a'_i=a_i+e_i$ with $\lVert e_i\rVert\le\epsilon\lVert a_i\rVert$. For example, multiply a perturbed unit direction by the original length $\lVert a_i\rVert$. The change in each normal has norm at most $(2\epsilon+\epsilon^2)\lVert a_i\rVert\lVert a_j\rVert$. Put $a=7653/10000$ and let $H$ be the sum of the positive edge weights times integer upper bounds for $\lVert a_i\rVert\lVert a_j\rVert$. Counting both loads on each edge gives
$$
aQ'(t)-P'(t)\ge aQ(t)-P(t)-(2+a)(2\epsilon+\epsilon^2)H\lVert t\rVert .
$$
On the same finitely many rays, the checker verifies $aQ(t)-P(t)>(2+a)(2\epsilon+\epsilon^2)H\lVert t\rVert$ using outward-rounded integer square roots. On each sign cone the right-hand norm is subadditive, $Q$ is linear and $P$ is subadditive, so the strict inequality extends to all nonzero $t$. Integration then excludes clearance $a$ for the perturbed tuple after every invertible common transformation. This order of perturbation and transformation fixes the metric in which the perturbation radius is measured.

### Replay

Run the following command from the repository root using Python 3 and a C++17 compiler.

```sh
python3 research/skew-direction-controls/check_projective.py
```

The verifier regenerates all 1,024 primary masks, reconstructs both tuples for each open all-skew label, reads the [integer edge weights](projective-weights.json.gz) and checks every extreme-ray ratio by rational arithmetic. The optimization used to find the weights is separate from verification.

## One parallel pair

For each of the 1,017 open one-pair labels, the certificate gives a placement of the parallel pair and eight oriented reference directions. For any choice of tangency feet with the recorded crossing signs, some cross-group clearance is strictly below $15199/20000=0.75995$ throughout the projective orbit of that tuple. At clearance $7653/10000$, the exclusion also holds if the eight unit directions are first perturbed independently through chord distance at most $1/12800$. Both parallel axes use the same perturbed direction. These families restrict one placement in each label. Other placements and direction tuples remain in the primary ledger. [Certificate table](one-pair-projective.json.gz)

The proof uses the signed normal inequality above with zero weight on the internal edge of the parallel pair. The two members contribute separate loads and can have arbitrary tangency feet. The checker also reconstructs the 56 determinant signs from the integer directions. To verify the primary label, it expands the grouped signs on the 35 cross-group pairs and tries both signs on the internal edge. Switching the odd-degree vertices gives the Eulerian representative. The checker tests its isomorphism to the enumerated primary mask or its reflection.

Run `python3 research/skew-direction-controls/check_one_pair.py` from the repository root. [Exact replay](check_one_pair.py)
