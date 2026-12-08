# Three-pair cell 99

At octagonal clearance, primary label 99 has 15,107 projected orders. The replay reconstructs those orders and checks a restriction witness or geometric exclusion for each. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Original order-cover restriction | 188 |
| Additional restriction | 14,888 |
| Earlier geometric exclusions | 31 |

The homogeneous shape `000333-000000001110100` has 94 determinant words. Midpoint inequalities exclude 21. The other 73 words use 80 circular layouts. Their rational subdivisions contain 370 nodes and 191 contradictory leaves. The verifier also rules out every layout outside the archive. [Angular proof](../homogeneous-pair-cells/README.md)

Run the complete census and all 96 additional kernel checks from the repository root.

```sh
python3 research/three-pair-cells-99/replay.py --workers 2
```
