# Remaining orders in three-pair cells 721, 934 and 970

At octagonal clearance, these cells admit 64,589 distinct projected direction orders. Exact restrictions exclude 64,393 from their union. The other 196 transfer to 71 homogeneous determinant words. [Certificate index and remaining layouts](certificates.json) · [Order transfers](restrictions.json.gz)

| Primary cell | Excluded orders | Open orders |
| --- | ---: | ---: |
| 721 | 51,495 | 196 |
| 934 | 21,859 | 88 |
| 970 | 14,651 | 108 |

The replay verifies the restriction for each projected order, checks the new kernels and proves that every layout outside the recorded lists is excluded. [Geometric proof](../homogeneous-pair-cells/README.md)

```sh
python3 research/three-pair-cells-721-934-970/replay.py --workers 4
```
