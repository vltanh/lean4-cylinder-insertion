# Two generic sign classes excluded at 153/200

Let $q=153/200$, write $u_i$ for a unit direction and $p_i$ for the tangent foot, and use the pair sign of $(p_i-p_j)\cdot(u_i\times u_j)$. The labels here index the 1,024 nine-line classes up to reversal of individual directions, relabeling and reflection. Generic means every triple of directions is linearly independent. Both classes below are impossible even with the weak inequality $d_{ij}\ge q$ on every pair.

## Class 0

Class 0 is the class in which all pair signs can be made equal. Choose them positive, using a reflection if needed. With $m_i=p_i\times u_i$, the positive pair numerator is $W_{ij}=m_i\cdot u_j+m_j\cdot u_i$. All directions lie in an open hemisphere. Otherwise some $w_i\ge0$ sum to one and satisfy $\sum_i w_i u_i=0$. Taking the dot product with $\sum_i w_i m_i$ gives $0=\sum_{i<j}w_iw_j W_{ij}>0$, as at least two coefficients are positive.

Project the directions from the origin onto an affine plane transverse to this hemisphere. If the nine projected points are in nonconvex position, some point is inside a triangle of three others, by planar Carathéodory and genericity. Extend those four labels to eight. The same point is strictly inside the convex hull of that eight-point subset. The certified nonconvex homogeneous-eight inequality at $q$ excludes the subset. The underlying check exhausts 3,314 nonconvex eight-point order types. For each it rebuilds necessary bearing inequalities and verifies integer Farkas combinations for every angular cut assignment. Its mathematical derivation is in `classification/homogeneous/bearing_proof.md`.

Otherwise all nine directions occur on their convex spherical hull. Let $h_{ij}$ be the unit tangent at $u_i$ toward $u_j$. Positive distances satisfy $d_{ij}=m_i\cdot h_{ij}+m_j\cdot h_{ji}$. In boundary cycle order, write $\beta_i$ for the exterior angle at $u_i$. Summing around the cycle and using $|m_i|=1$ gives
$$
\min_{i<j}d_{ij}\ \le\ \frac19\sum_i d_{i,i+1}
\ \le\ \frac29\sum_i\sin(\beta_i/2)
\ \le\ 2\sin(\pi/9)
\ <\ 2\pi/9\ <\ 44/63\ <\ 153/200 .
$$
The last weak inequality uses concavity and $\sum_i\beta_i=2\pi-\mathrm{area}\le2\pi$. This nine-vertex estimate supplies the strict margin at the rational threshold. An eight-vertex convex cycle gives the larger bound $2\sin(\pi/8)$, so the argument does not exclude the other four classes that merely contain a homogeneous eight.

## Class 46

For its Eulerian representative, put the nine labels on the rows $(0,8,3)$, $(7,1,4)$, $(5,2,6)$. Selected edges are the pairs sharing a row or a column, the $3\times3$ rook graph. The original determinant argument and its finite checks apply at $q$ on generic inputs. Their use of a higher insertion threshold in passing to nondegenerate triples occurs before this finite test.

Give the 84 direction triples their determinant signs. Every such word satisfies 630 common-index Grassmann–Plücker sign constraints. On four- and five-direction restrictions, signed dependencies impose projection-balance inequalities. The checker verifies integer Farkas multipliers for the excluded projection systems. In the angular restrictions the signed projections of unit feet are bounded by the prescribed pair clearance. Once a ray sector is chosen, the bearing angles satisfy necessary rational linear inequalities. The cosine bounds are outward enclosures, and Z3 certifies infeasibility of 66 systems, including 55 on six directions. Mapping the local contradictions back to the nine labels gives 8,100 shorter-support clauses and 62,496 six-direction clauses. The resulting finite Boolean system is unsatisfiable. The optional symmetry reduction verifies 72 rook graph automorphisms and 72 edge-complement maps.

## Six classes at the common search threshold

The [boundary theorem](boundary-cycles.md) gives $d_*-8\cdot10^{-11}<127031/165974<d_*$. The homogeneous-eight order-type certificate and the boundary theorem exclude classes 0, 165, 717, 972 and 1023 at this rational threshold. Class 46 is excluded at $153/200$, hence also here. This leaves 1,018 whole classes. The same boundary theorem excludes a specified direction order in class 773.

## Reconciliation with PR #4

The [PR #4 census](https://github.com/vltanh/lean4-cylinder-insertion/pull/4) has 2,980 open combinations of sign class and parallel-pair count. Of these, 945 have two parallel pairs, 1,017 have one, and 1,018 have none. Every three-pair combination is excluded. The generic reduction on this branch still requires the 1,018 classes with no parallel pairs.

At $153/200$, the [combined angular certificates](chamber-certificate/full-orders.md) exclude 1,952 of the 2,036 labelled orders archived by PR #4. At least one entire determinant order is excluded in every open class. Both archived orders are excluded in 934 classes. The [27 seven-line witnesses](seven-signs/README.md) realize every pair-sign type on seven axes above the target. The [closest-foot bounds](closest-pose.md) also exclude three specified regions of anchor poses at octagonal clearance across all sign classes. All 1,018 sign classes still admit other orders to investigate.

## Reproduction

From the repository root, replay the rook graph and its angular and Boolean tests with a C++17 compiler, Python 3.10 or later and the Z3 shared library.

```sh
python3 classification/geometry/skew46/rook_graph.py
python3 classification/geometry/skew46/replay.py --workers 2
```

Adding `--without-symmetry` to the second command omits the lexicographic restrictions. To reconstruct the integer cosine table, run `python3 classification/geometry/four_pairs/cap_table.py` and compare its 361 entries with `classification/geometry/three_pairs/cap_cos.h`.

For homogeneous directions, use the following commands from `classification/homogeneous` with Python, NumPy, and a C++17 compiler. The certificates, order table and original mathematical descriptions come from the project source snapshot `ce912f9109da7e102ef6c5e5450994ab5226ca81`.

```sh
python3 restore.py
g++ -O3 -std=c++17 complete.cpp -o /tmp/perturbation-order-types
/tmp/perturbation-order-types orient8.txt
python3 check.py orient8.txt proofs --all-nonconvex
```

The first check enumerates every extension of a realizable affine order using necessary determinant identities, yielding 3,315 eight-point order types including the unique convex one. The second checks 348,824 nonnegative integer combinations covering 23,523,290 cut assignments.
