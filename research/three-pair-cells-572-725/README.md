# Remaining orders in three-pair cells 572 and 725

Both primary cells remain open at octagonal clearance. After reconstructing all placements of the parallel pairs, the 6 determinant words below cover every unresolved order. They belong to the homogeneous shape `000333-000000000011110`, with three parallel pairs of width 45° and three singleton axes. [Certificate index and remaining layouts](certificates.json) · [Order transfers](restrictions.json.gz)

| Primary label | Distinct projected orders | Excluded | Open |
| ---: | ---: | ---: | ---: |
| 572 | 44,730 | 44,706 | 24 |
| 725 | 15,098 | 15,074 | 24 |

The union contains 47,924 distinct projected orders. The same 24 orders remain in both cells, with four equivalent orders for each open word. For each word the midpoint inequalities exclude every singleton layout outside its listed layouts. Word 227812 admits two candidate layouts from that test. Its rational subdivision excludes $(1,0,0)$, leaving $(0,0,0)$. [Layout certificate for 227812](branch-000333-000000000011110-227812-L100.json.gz) · [Midpoint and shared-side proofs](../homogeneous-pair-cells/README.md)

| Open determinant words | Remaining singleton layout |
| --- | --- |
| 65548, 97791, 196620, 227812, 227820 | $(0,0,0)$ |
| 97787 | $(4,0,0)$ |

The archive uses 192 homogeneous words across three shapes. Exact midpoint or shared-side certificates cover 186 of them. In the shape containing the 6 open words, midpoint inequalities exclude 40 words directly and shared-side subdivisions exclude 21. The replay reconstructs both primary cells, verifies the transfers, checks each new completed kernel, and verifies coverage of the listed layouts.

```sh
python3 research/three-pair-cells-572-725/replay.py --workers 3
```
