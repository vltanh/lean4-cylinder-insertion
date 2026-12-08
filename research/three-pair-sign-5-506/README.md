# Three-pair cells 5 and 506

At clearance $2\sin(\pi/8)$, primary sign labels 5 and 506 exclude every arrangement with three parallel pairs and three singletons. The reconstruction gives 16,406 projected orders for label 5 and 18,873 for label 506. Their union contains 23,375 orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Restrictions in the original order cover | 11,199 |
| Geometric exclusions | 104 |
| Additional restriction witnesses | 12,072 |

The additional restrictions use 23 shape variants and 88 kernel references. Of the 35 references outside the earlier archives, one is a [rational half-side certificate](../half-side-cells/README.md) and 34 are determinant words of the homogeneous shape `000333-000000000001111`. Midpoint inequalities exclude 17 of those words. The [shared-side verifier](../homogeneous-pair-cells/README.md) excludes another 14 within the initial angular ranges. Three words require the subdivisions below.

| Determinant word | Subdivision nodes | Contradictory leaves |
| --- | ---: | ---: |
| [108](../homogeneous-pair-cells/branch-000333-000000000001111-108.json.gz) | 244 | 86 |
| [1004](../homogeneous-pair-cells/branch-000333-000000000001111-1004.json.gz) | 89 | 32 |
| [228332](../homogeneous-pair-cells/branch-000333-000000000001111-228332.json.gz) | 145 | 52 |

To regenerate both order censuses, verify their restriction witnesses and replay the 35 additional kernel references, run the following command from the repository root.

```sh
python3 research/three-pair-sign-5-506/replay.py --workers 4
```
