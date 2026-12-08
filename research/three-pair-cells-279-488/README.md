# Three-pair cells 279 and 488

At octagonal clearance, the reconstruction gives 19,065 projected orders for primary label 279 and 20,559 for label 488. Their union contains 27,720 distinct orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Original order-cover restriction | 3,995 |
| Additional restriction | 23,447 |
| Two normalized pairs | 142 |
| Earlier geometric exclusions | 136 |

The homogeneous shape `000333-000000011101000` has 48 determinant words. The midpoint inequalities exclude 32 words. The remaining 16 use 18 circular layouts. Their rational subdivisions contain 31 nodes and 23 contradictory leaves. The shared-side checker verifies every enclosure and tests that the listed layouts cover each word. [Angular proof](../homogeneous-pair-cells/README.md)

Run the complete census and all 50 additional kernel checks from the repository root.

```sh
python3 research/three-pair-cells-279-488/replay.py --workers 2
```
