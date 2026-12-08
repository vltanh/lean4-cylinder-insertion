# Three-pair cells 253 and 576

At octagonal clearance, exact restrictions exclude all 54,314 distinct projected orders across the two cells. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Primary cell | Excluded orders |
| --- | ---: |
| 253 | 34,106 |
| 576 | 32,112 |

The replay verifies the exact restriction on each order and all additional geometric kernels. [Geometric proof](../homogeneous-pair-cells/README.md)

```sh
python3 research/three-pair-cells-253-576/replay.py --workers 4
```
