# Three parallel pairs in sign class 8

At octagonal clearance, sign class 8 excludes the parallel multiplicities $2+2+2+1+1+1$. The projection replay generates 16,850 determinant orders across every compatible placement of the pairs. It checks each of the 16,368 additional restriction records against its source order, endpoint mask, width and crossing signs. [Certificate index](certificates.json) · [Restriction records](restrictions.json.gz)

| Exclusion | Projected orders |
| --- | ---: |
| Original order-cover restrictions | 260 |
| Earlier geometric exclusions | 222 |
| Additional transfers outside the final homogeneous family | 15,996 |
| Transfers to a full homogeneous six-direction order | 372 |
| **Total** | **16,850** |

The last 372 records retain all nine feet and all six direction groups. Symmetry reduces them to 31 determinant words of shape `000333-000000000111000`. Each of its three homogeneous parallel pairs can be narrowed to 45 degrees. For 13 words, the midpoint inequalities already contradict one another. For the other 18, exact rational bounds couple the spherical side shared by different triples. Four require subdivision. The checker verifies the layout complement, every bound, both closed children of each split and the contradiction at each leaf. An additional five-direction strict half-side certificate uses word 164 of shape `02333-0000000111`. [Homogeneous-order proof](../homogeneous-pair-cells/README.md) · [Shared-side proof](../half-side-cells/README.md)

Run from the repository root.

```sh
python3 research/three-pair-cell-eight/replay.py --workers 4
```
