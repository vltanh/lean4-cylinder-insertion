# Direction orders surviving the small all-skew catalogue

Every one of the 1,018 open all-skew primary labels admits nine integer vectors for which all 84 direction determinants are nonzero, the four-axis projection conditions hold and every one of the 70 listed angular restrictions passes. All 1,018 labels also admit an ordering and orientation of the same nine projective directions
$$v_j=(1,j,j^2),\qquad 0\le j<9.$$
For that second choice every convex boundary of eight or nine directions has crossing signs of both senses. Thus the existing small-system tests and the monochromatic convex-boundary theorem together still leave a determinant assignment in every open all-skew label. This statement concerns the direction and crossing-sign tests. Realizing all these signs and distances with nine tangency feet is a separate condition.

The first [certificate](skew-directions.json) gives one direct list of nine integer triples per label. The second entry in each record is a signed permutation. Its value $\pm(j+1)$ assigns direction $\pm v_j$ to that label. Consecutive Vandermonde determinants have the sign of $(b-a)(c-a)(c-b)$, so every ordered strictly convex nonagon in an open hemisphere realizes the same unsigned order type.

The fixed [angular catalogue](skew-restrictions.json) has one four-direction word, ten five-direction words and 59 six-direction words. It includes the 55 six-direction exclusions from the [rook-graph proof](../../classification/geometry/skew46/proof.md) and the all-singleton restrictions used by the parallel-pair certificates. The replay expands the kernels under every permutation, sign switch of individual axes, reflection, and simultaneous reversal of all directions. Its bit order agrees with the original finite reduction. It also recomputes the 1,024 original primary sign masks up to reflection.

There are only two all-singleton projection signatures in the original four- and five-axis Farkas list. Both are monochromatic. For any four independent-in-triples directions, let $c_i$ be the nonzero signed cofactors of their unique linear dependence. Switch each direction by $\operatorname{sgn}(c_i)$, making the dependence positive. Its six crossing signs must contain both signs. Indeed, writing $m_i=p_i\times u_i$, the sum of $|c_i c_j|(m_i\cdot u_j+m_j\cdot u_i)$ over pairs is zero. A monochromatic five-axis extension always has a monochromatic four-axis restriction in the same switching, so the four-axis test covers the extension check as well.

For the conic certificate the verifier exhausts the reorientations of each standard subset size. Only the original orientation, up to simultaneous reversal, has all its vertices extreme. In that orientation the order is the increasing order of the conic parameters. The verifier inspects all nine deletions and the entire boundary for each label. The separation threshold in the convex-boundary theorem includes equality. The scope here is the fixed catalogue, these cofactor tests and the stated convex boundaries. New six-axis geometric kernels, seven- through nine-axis joint restrictions, and full metric realizability remain separate questions.

From this directory run

~~~sh
python3 verify.py --repository ../..
~~~

The [signed clearance bounds](dual.md) cover a neighborhood of the first integer direction tuple in each class for all tangency feet.

The [projective clearance bound](projective.md) excludes every common invertible linear image of both direction tuples in every open label. For the first 1,018 projective families the minimum distance is below $0.729$, and for the 1,018 conic families it is below $0.74$. The bound at $0.7653$ also allows each input direction to move independently before applying the transformation.
