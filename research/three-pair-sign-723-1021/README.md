# Three-pair cells 723 and 1021

At clearance $2\sin(\pi/8)$, primary sign labels 723 and 1021 exclude every arrangement with three parallel pairs and three singletons. Reconstruction gives 26,120 projected orders for label 723 and 27,875 projected orders for label 1021. Their union contains 42,091 orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Restrictions in the original order cover | 14,973 |
| Additional restriction witnesses | 26,826 |
| Earlier geometric exclusions | 292 |

The orders with shape `000333-000000000011001` use the 52 determinant words replayed for [label 1014](../three-pair-sign-1014/README.md). The additional restrictions use 68 shape variants and 314 kernel references. Among the 69 determinant words of the homogeneous shape `000333-000000000111011`, 26 are excluded by midpoint inequalities. The remaining 43 have 45 possible circular layouts. The verifier checks coverage of these layouts and the rational bounds on every tree. The proofs use 214 nodes and 109 contradictory leaves. [Shared-side verifier](../homogeneous-pair-cells/branch_replay.py)

| Determinant word with multiple layouts or nodes | Layouts | Nodes | Contradictory leaves |
| --- | ---: | ---: | ---: |
| [3583](../homogeneous-pair-cells/branch-000333-000000000111011-3583.json.gz) | 2 | 2 | 2 |
| [4095](../homogeneous-pair-cells/branch-000333-000000000111011-4095.json.gz) | 2 | 2 | 2 |
| [6508](../homogeneous-pair-cells/branch-000333-000000000111011-6508.json.gz) | 1 | 87 | 34 |
| [6636](../homogeneous-pair-cells/branch-000333-000000000111011-6636.json.gz) | 1 | 57 | 23 |
| [268652](../homogeneous-pair-cells/branch-000333-000000000111011-268652.json.gz) | 1 | 28 | 10 |

Run the following command from the repository root to regenerate the census, verify each restriction and replay all 122 additional kernel references.

```sh
python3 research/three-pair-sign-723-1021/replay.py --workers 4
```
