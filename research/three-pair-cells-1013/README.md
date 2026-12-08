# Three-pair cell 1013

At octagonal clearance the replay excludes every projected order for cell 1013. There are 26,783 projected orders. The original order cover excludes 7,581, additional restrictions exclude 18,944 and earlier geometric exclusions account for the remaining 258. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

Midpoint inequalities exclude 32 homogeneous determinant words. The other 36 words require 36 circular layouts. Their rational subdivisions contain 1,353 nodes and 510 contradictory leaves. The verifier checks that the archives cover every admissible layout, including boundaries. [Angular proof](../homogeneous-pair-cells/README.md)

Run the full census and geometric replay from the repository root.

```sh
python3 research/three-pair-cells-1013/replay.py --workers 4
```
