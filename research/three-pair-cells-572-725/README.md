# Remaining orders in three-pair cells 572 and 725

Both primary cells remain open at octagonal clearance. After reconstructing all placements of the parallel pairs, the 3 determinant words below cover every unresolved order. They belong to the homogeneous shape `000333-000000000011110`, with three parallel pairs of width 45° and three singleton axes. [Certificate index and remaining layouts](certificates.json) · [Order transfers](restrictions.json.gz)

| Primary label | Distinct projected orders | Excluded | Open |
| ---: | ---: | ---: | ---: |
| 572 | 44,730 | 44,718 | 12 |
| 725 | 15,098 | 15,086 | 12 |

The union contains 47,924 distinct projected orders. The same 12 orders remain in both cells, with four equivalent orders for each open word. For each word the midpoint inequalities exclude every singleton layout outside its listed layouts. [Midpoint and shared-side proofs](../homogeneous-pair-cells/README.md)

| Open determinant words | Remaining singleton layout |
| --- | --- |
| 65548, 97791, 196620 | $(0,0,0)$ |

The archive uses 192 homogeneous words across three shapes. Exact midpoint or shared-side certificates cover 189 of them. In the shape containing the 3 open words, midpoint inequalities exclude 40 words directly and shared-side subdivisions exclude 24. The replay reconstructs both primary cells, verifies the transfers, checks each new completed kernel, and verifies coverage of the listed layouts.

```sh
python3 research/three-pair-cells-572-725/replay.py --workers 3
```
