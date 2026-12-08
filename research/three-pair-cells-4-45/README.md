# Three-pair cells 4 and 45

At octagonal clearance the replay excludes every projected order for cells 4 and 45. There are 14,144 projected orders for cell 4 and 12,177 for cell 45. Their union has 14,417 orders. The original order cover excludes 1,744, additional restrictions exclude 12,601 and earlier geometric exclusions account for the remaining 72. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

Midpoint inequalities exclude 5 homogeneous determinant words. The other 17 words require 23 circular layouts. Their rational subdivisions contain 8,942 nodes and 3,128 contradictory leaves. The verifier checks that the archives cover every admissible layout, including boundaries. [Angular proof](../homogeneous-pair-cells/README.md)

Run the full census and geometric replay from the repository root.

```sh
python3 research/three-pair-cells-4-45/replay.py --workers 4
```
