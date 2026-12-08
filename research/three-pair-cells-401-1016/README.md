# Three-pair cells 401 and 1016

At octagonal clearance, exact restrictions exclude all 47,370 distinct projected orders across these cells. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Primary cell | Excluded orders |
| --- | ---: |
| 401 | 19,005 |
| 1016 | 40,269 |

The replay checks the complete order census and all additional geometric kernels. [Geometric proof](../homogeneous-pair-cells/README.md)

```sh
python3 research/three-pair-cells-401-1016/replay.py --workers 4
```
