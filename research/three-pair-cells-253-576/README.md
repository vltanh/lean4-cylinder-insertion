# Remaining orders in three-pair cells 253 and 576

The two cells have 54,314 distinct projected orders at octagonal clearance. Exact restrictions exclude 54,305 orders from their union. The remaining 9 transfer to 9 homogeneous determinant words. [Remaining layouts and certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Primary cell | Excluded orders | Open orders |
| --- | ---: | ---: |
| 253 | 34,097 | 9 |
| 576 | 32,103 | 9 |

Midpoint inequalities exclude 88 homogeneous words and rational shared-side bounds exclude 36 more. The replay checks every order transfer, every new kernel, and the list of circular layouts for each pending word. [Geometric proof](../homogeneous-pair-cells/README.md)

```sh
python3 research/three-pair-cells-253-576/replay.py --workers 4
```
