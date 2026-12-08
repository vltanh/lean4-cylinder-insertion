# Projection reduction for two parallel pairs

The parallel multiplicities are $2+2+1+1+1+1+1$. Rigidly rotate the seven groups through small angles so their directions have no dependent triple, every cross-group clearance stays greater than $153/200$, and the relative signs and within-pair foot separations are preserved. This is possible at the original clearance $2\sin(\pi/8)>153/200$, including at a contact. The [grouped projection argument](../../classification/geometry/three_pairs/proof.md) applies to any retained four or five directions.

The checker regenerates the 1,024 sign labels and all placements of the two pairs in **each selected label**. The projected common-normal ordering and cap constraints come from the [geometric sign classification](../../classification/projected_signs/projection_classification.md). In a grouped pattern, each doublet has a lower bound of 45, 99, or 152 degrees on the angle between its feet. The bound records information from the whole configuration and can be carried to restrictions omitting the group responsible for it.

A four-set of directions has a unique dependence, up to scaling. Orient its four vectors using the signs of the cofactors so that they have a dependence with positive coefficients. Every fifth vector can receive either coefficient sign in an extension of this dependence. Indeed the original four span three-space, so an arbitrarily small coefficient of the chosen sign at the fifth vector can be compensated by changes to the four original coefficients preserving their signs. Each of the resulting four- and five-group patterns must pass the projection inequalities.

The [projection certificate archive](projection_certificates.json) records three types of exclusion.

- The 257 Farkas records are positive integer linear combinations of the named model's projection inequalities. The replay checks that every variable cancels and that the resulting constant bound is strictly negative. The coefficient builder and its proof are the same as in the [three-pair projection reduction](../../classification/geometry/three_pairs/proof.md).
- For 135 further four-group patterns, the four directions have been oriented to positive dependence, so their triple-determinant signs alternate in the increasing complementary-minor indexing. This is determinant word 5 up to global reversal. The checker regenerates and solves their rational angular formulas, using the [angular restrictions and hemisphere cuts](../three-doublet-hemispheres/README.md) and the [side-sine bounds](../direction-area/sine_metric.md) where specified. It regenerates the outward trigonometric tables before solving.
- In each of the remaining 1,472 records, a realization of the model on the left would realize the recorded forbidden pattern on the right. A doublet may be retained with any weaker listed width bound or replaced by either of its two feet. If it was the outer group on a split edge, retaining endpoint zero leaves the first cross-sign and retaining endpoint one reverses it. Every other cross-sign remains the sign of the selected physical feet. These operations preserve all direction dependences. The replay searches independently for a permitted restriction and matches its canonical name to the forbidden kernel. On a fixed dependence the canonicalization allows relabeling, reversal of all cross-signs and exchange of endpoint labels. The prescribed signs of the coefficients stay fixed.

The seven directions have 35 increasing triple determinants. Up to reversal of all determinant signs, the common-index Grassmann–Plücker checks retain 1,743,360 candidate words, covering every generic realization. For each grouped sign pattern and each word the checker evaluates the four-direction cofactor sign choices consistently across all 35 four-sets and both extensions to each fifth group. It discards a word only when one of the above 1,864 exclusions applies.

| Primary sign label | Admissible raw groupings | Distinct grouped sign patterns | Patterns surviving projection | Surviving pattern/word pairs |
|---|---:|---:|---:|---:|
| 17 | 200 | 52 | 23 | 4,765 |
| 117 | 219 | 157 | 45 | 28,442 |
| 232 | 170 | 93 | 28 | 18,825 |
| 394 | 171 | 94 | 43 | 36,136 |
| 767 | 213 | 157 | 39 | 15,316 |
| 885 | 222 | 160 | 58 | 46,264 |
| 895 | 216 | 158 | 42 | 21,988 |
| 911 | 206 | 55 | 23 | 6,848 |
| 947 | 242 | 146 | 40 | 8,488 |

Every raw grouping entered the replay, including all groupings rejected by the earlier two-pair classification. This intermediate table is the input to the separate angular cover.
