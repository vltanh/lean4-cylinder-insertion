# Three-pair sign classes 607 and 894

At clearance $2\sin(\pi/8)$, each of these two primary sign classes excludes every arrangement with three parallel pairs and three singletons. The replay regenerates 13,280 projected orders for label 607 and 12,734 for label 894. The two sets overlap. Their union contains 14,110 distinct orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct projected orders |
| --- | ---: |
| Restrictions in the original order cover | 544 |
| Cyclic straddling of three pairs | 103 |
| Additional restriction witnesses | 13,463 |
| **Total** | **14,110** |

Four of the additional witnesses preserve all six direction groups. Each doublet has homogeneous crossings to every other group and can be narrowed to 45 degrees. Relabeling and reversing directions, exchanging endpoints, and reflection reduce the four orders to two determinant words in the shape `000333-000000011101100`. The transfer verifier checks each symmetry and every crossing sign. [Normalization and midpoint constraints](../homogeneous-pair-cells/README.md) · [Equivalence verifier](../three-doublet-transfer/restrictions.py)

| Projected determinant words | Representative | Subdivision nodes | Contradictory leaves |
| --- | ---: | ---: | ---: |
| 97980, 184800 | 97980 | 400 | 149 |
| 458819, 461855 | 458819 | 532 | 192 |

For each representative, the midpoint constraints and the hemisphere area inequalities first rule out the other choices of local circular cut. On the remaining layout, all triangles incident to an edge must give the same spherical side. The verifier checks each rational enclosure before using its upper secant for the negative logarithm of sine. At a split it retains both closed children. Each terminal system has an exact contradiction, and the verifier checks that the children cover the original domain. Five further six-direction or smaller half-side certificates support the order transfers. [Subdivision verifier](../homogeneous-pair-cells/branch_replay.py) · [Shared-side certificates](../half-side-cells/README.md)

From the repository root, run the following command to verify the primary census, the five additional half-side certificates, and both homogeneous subdivisions.

```sh
python3 research/homogeneous-three-pair-cells/replay.py --workers 4
```
