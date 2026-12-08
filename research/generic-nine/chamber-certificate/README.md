# Six-axis angular certificates for archived determinant orders

At clearance $153/200$, 201 six-axis restrictions exclude 1,388 of the 2,036 labelled determinant orders in PR #4's archive. PR #4 already excluded its specific direction families for all feet. The order of an oriented direction tuple is the list of signs of its 84 triple determinants. Each exclusion covers arbitrary choices of directions with those signs and arbitrary unit tangency feet having the prescribed pair signs.

| Archived orders excluded in a sign class | Classes |
|---|---:|
| Both integer and conic orders | 475 |
| Integer order only | 55 |
| Conic order only | 383 |
| Neither by these 201 restrictions | 105 |
| Total | 1,018 |

Thus the certificate excludes the integer order in 530 classes, the conic order in 858, and at least one of the two in 913. Each of the 1,018 classes permits additional determinant orders. These counts concern the two archived choices per class. [Archived direction catalogue and its original guarantees](https://github.com/vltanh/lean4-cylinder-insertion/tree/08197a02ce7462d86fb8f9ef2cba13d53373a5cc/research/skew-direction-controls)

The [combined nine-axis replay](full-orders.md) extends coverage to at least one complete determinant order in all 1,018 sign classes.

## Why a local contradiction excludes the full order

Fix six of the nine labels and give the six directions the inherited triple signs and the inherited pair signs. At each axis the triple signs determine the circular order of the signed common normals in its tangent plane. Choose a sector for the tangency foot in that circle. The bearing angles to each incident common normal are affine functions of the ordered angular coordinates inside each possible sector. The two signed projections of the feet onto a common unit normal must differ by at least $153/200$ in the prescribed sense. The angular formula imposes necessary rational linear bounds on these two bearings using the certified outward cosine bounds. It also imposes the spherical triangle angle inequalities for each triple. A physical realization supplies a satisfying assignment in one of the permitted sectors. Consequently an UNSAT decision for this finite disjunction rules out every realization of the six-axis restriction. Every nine-axis realization would restrict to such a realization. [Derivation and cosine-table checks](../../../classification/geometry/skew46/proof.md)

The rows of [kernels.csv](kernels.csv) specify the 15 pair-sign bits in lexicographic pair order and the 20 negative triple-sign bits as an integer in increasing subset-mask order. The prefix consisting of six threes denotes six singleton direction groups. The verifier regenerates each rational linear formula and checks its UNSAT result. It then expands these restrictions under all 720 label permutations, individual reversals of direction, and simultaneous change of all pair signs induced by central inversion. Central inversion can be represented by $(p_i,u_i)\mapsto(-p_i,u_i)$ on the underlying unoriented lines. Reversing every direction together also negates all triple determinants and preserves all pair signs.

To compare two local arrays efficiently, orient the five other axes so that all edges incident to the first have positive sign. Up to reversing every direction, this choice is unique. Choose the remaining common reversal to make the first triple positive. Equality of the resulting arrays is therefore exactly equivalence under the six individual direction reversals. The verifier applies this normalization after accounting for permutation parity and the possible inversion.

### Class 770

In the archived integer tuple, the ordered labels $(0,1,3,4,7,8)$ have pair bits 000111011101011 and negative determinant word 533098. Reorder these labels as $(7,0,4,3,8,1)$, reverse the directions at original labels $7,0,8,1$, and invert all feet. The resulting pair bits are 000000001010110, and the determinant word is 117958. That six-axis angular system is UNSAT. Every realization of the archived integer order in class 770 therefore has minimum clearance strictly below $153/200$.

In the archived conic tuple, labels $(0,1,2,3,4,7)$ give pair bits 000010101011100 and determinant word 70179. Reorder as $(3,7,0,4,2,1)$, reverse labels $7,0,2$, and invert all feet. This gives the same canonical pair bits and determinant word 1352, a second UNSAT row.

## Exact replay and per-class table

From the repository root, use the archived file at the pinned PR #4 commit. The file checksum and the checksum of the primary mask table are verified before use. The replay needs Python 3.10 or newer, the Z3 shared library, and the angular scripts in this repository.

~~~sh
git fetch origin refs/pull/4/head
git show 08197a02ce7462d86fb8f9ef2cba13d53373a5cc:research/skew-direction-controls/skew-directions.json > /tmp/skew-directions-pr4.json
python3 research/generic-nine/chamber-certificate/check.py /tmp/skew-directions-pr4.json \
  --workers 2 --table /tmp/generic-nine-chambers.csv
~~~

Each CSV row gives the first matched six-label face, sign shape and determinant word for each of the two archived orders. An empty field means that this particular certificate found no matching face.
