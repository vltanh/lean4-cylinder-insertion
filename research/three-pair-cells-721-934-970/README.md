# Three-pair cells 721, 934 and 970

At octagonal clearance, exact restrictions exclude all 64,589 distinct projected orders across these cells. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Primary cell | Excluded orders |
| --- | ---: |
| 721 | 51,691 |
| 934 | 21,947 |
| 970 | 14,759 |

The replay checks the complete order census and all additional geometric kernels. Together with the earlier exclusions, these three labels close the last entries in the three-parallel-pair row. [Geometric proof](../homogeneous-pair-cells/README.md)

```sh
python3 research/three-pair-cells-721-934-970/replay.py --workers 4
```
