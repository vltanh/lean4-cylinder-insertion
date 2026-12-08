# Three-pair cells 133 and 1006

At clearance $2\sin(\pi/8)$, primary sign labels 133 and 1006 exclude every arrangement with three parallel pairs and three singletons. Reconstruction gives 24,011 projected orders for label 133 and 15,049 projected orders for label 1006. Their union contains 27,156 orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Restrictions in the original order cover | 12,086 |
| Additional restriction witnesses | 14,726 |
| Earlier geometric exclusions | 344 |

The additional restrictions use 78 shape variants and 313 kernel references. Among the 78 determinant words of the homogeneous shape `000333-000000001010000`, 46 are excluded by midpoint inequalities. The remaining 32 have 39 possible circular layouts. The verifier checks coverage of these layouts and the rational bounds on every tree. The proofs use 428 nodes and 174 contradictory leaves. [Shared-side verifier](../homogeneous-pair-cells/branch_replay.py)

| Determinant word with multiple layouts or nodes | Layouts | Nodes | Contradictory leaves |
| --- | ---: | ---: | ---: |
| [1939](../homogeneous-pair-cells/branch-000333-000000001010000-1939.json.gz) | 1 | 37 | 13 |
| [33919](../homogeneous-pair-cells/branch-000333-000000001010000-33919.json.gz) | 1 | 57 | 20 |
| [34043](../homogeneous-pair-cells/branch-000333-000000001010000-34043.json.gz) | 2 | 2 | 2 |
| [34331](../homogeneous-pair-cells/branch-000333-000000001010000-34331.json.gz) | 2 | 2 | 2 |
| [34335](../homogeneous-pair-cells/branch-000333-000000001010000-34335.json.gz) | 1 | 29 | 11 |
| [34459](../homogeneous-pair-cells/branch-000333-000000001010000-34459.json.gz) | 2 | 2 | 2 |
| [42233](../homogeneous-pair-cells/branch-000333-000000001010000-42233.json.gz) | 1 | 2 | 1 |
| [77572](../homogeneous-pair-cells/branch-000333-000000001010000-77572.json.gz) | 2 | 2 | 2 |
| [110092](../homogeneous-pair-cells/branch-000333-000000001010000-110092.json.gz) | 1 | 50 | 18 |
| [184859](../homogeneous-pair-cells/branch-000333-000000001010000-184859.json.gz) | 2 | 2 | 2 |
| [184863](../homogeneous-pair-cells/branch-000333-000000001010000-184863.json.gz) | 1 | 36 | 13 |
| [184987](../homogeneous-pair-cells/branch-000333-000000001010000-184987.json.gz) | 2 | 2 | 2 |
| [193177](../homogeneous-pair-cells/branch-000333-000000001010000-193177.json.gz) | 1 | 55 | 20 |
| [227852](../homogeneous-pair-cells/branch-000333-000000001010000-227852.json.gz) | 1 | 31 | 11 |
| [260620](../homogeneous-pair-cells/branch-000333-000000001010000-260620.json.gz) | 1 | 32 | 11 |
| [446591](../homogeneous-pair-cells/branch-000333-000000001010000-446591.json.gz) | 1 | 31 | 12 |
| [446713](../homogeneous-pair-cells/branch-000333-000000001010000-446713.json.gz) | 1 | 14 | 7 |
| [446715](../homogeneous-pair-cells/branch-000333-000000001010000-446715.json.gz) | 2 | 2 | 2 |
| [522348](../homogeneous-pair-cells/branch-000333-000000001010000-522348.json.gz) | 1 | 27 | 10 |

Run the following command from the repository root to regenerate the census, verify each restriction and replay all 81 additional kernel references.

```sh
python3 research/three-pair-sign-133-1006/replay.py --workers 4
```
