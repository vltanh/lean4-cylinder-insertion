# Three-pair cells 85 and 536

At octagonal clearance the projected direction orders for cells 85 and 536 have 27,228 distinct elements. The exact restriction and geometric checks exclude every order. [Certificate index](certificates.json) · [Restriction records](restrictions.json.gz)

| Sign label | Projected orders |
| --- | ---: |
| 85 | 18,522 |
| 536 | 20,610 |

The archive uses 68 canonical homogeneous words. Direct midpoint contradictions cover 45. The other 23 use circular layouts and shared spherical sides. Each subdivision includes its boundary. [Word registry](../homogeneous-pair-cells/words.json) · [Geometric proof](../homogeneous-pair-cells/README.md)

Run the complete replay from the repository root.

```sh
python3 research/three-pair-cells-85-536/replay.py --workers 4
```
