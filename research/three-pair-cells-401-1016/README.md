# Remaining orders in three-pair cells 401 and 1016

At octagonal clearance, these cells admit 47,370 distinct projected direction orders. Exact restrictions exclude 47,359 from their union. The other 11 transfer to 11 homogeneous determinant words. [Certificate index and remaining layouts](certificates.json) · [Order transfers](restrictions.json.gz)

| Primary cell | Excluded orders | Open orders |
| --- | ---: | ---: |
| 401 | 18,994 | 11 |
| 1016 | 40,258 | 11 |

The replay verifies the restriction for each projected order, checks the new kernels and proves that every layout outside the recorded lists is excluded. [Geometric proof](../homogeneous-pair-cells/README.md)

```sh
python3 research/three-pair-cells-401-1016/replay.py --workers 4
```
