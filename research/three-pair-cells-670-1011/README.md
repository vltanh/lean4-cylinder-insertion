# Three-pair cells 670 and 1011

At octagonal clearance the projected direction orders for cells 670 and 1011 have 26,509 distinct elements. The exact restriction and geometric checks exclude every order. [Certificate index](certificates.json) · [Restriction records](restrictions.json.gz)

| Sign label | Projected orders |
| --- | ---: |
| 670 | 23,013 |
| 1011 | 15,400 |

The archive uses 56 canonical homogeneous words. Direct midpoint contradictions cover 26. The other 30 use circular layouts and shared spherical sides. Each subdivision includes its boundary. [Word registry](../homogeneous-pair-cells/words.json) · [Geometric proof](../homogeneous-pair-cells/README.md)

Run the complete replay from the repository root.

```sh
python3 research/three-pair-cells-670-1011/replay.py --workers 4
```
