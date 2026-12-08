# Three-pair cells 572 and 725

At octagonal clearance, the replay excludes all 44,730 projected orders in primary cell 572 and all 15,098 in primary cell 725. Their union contains 47,924 distinct orders. [Certificate index](certificates.json) · [Order transfers](restrictions.json.gz)

| Exclusion | Distinct projected orders |
| --- | ---: |
| Original order cover | 8,207 |
| Additional restrictions | 39,193 |
| Two normalized pairs | 166 |
| Previous geometric exclusions | 358 |

The transfers use 192 homogeneous determinant words across three shapes. In shape `000333-000000000011110`, the midpoint inequalities exclude 40 words. Rational shared-side subdivisions exclude the remaining 27 across 28 circular layouts. Their 2,411 nodes include 887 contradictory leaves. Word 227812 requires two layouts, $(0,0,0)$ and $(1,0,0)$. The replay checks the enclosure of all layouts and verifies each final contradiction. [Midpoint and shared-side proofs](../homogeneous-pair-cells/README.md)

```sh
python3 research/three-pair-cells-572-725/replay.py --workers 3
```
