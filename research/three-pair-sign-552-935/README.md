# Three-pair cells 552 and 935

At clearance $2\sin(\pi/8)$, primary sign labels 552 and 935 exclude every arrangement with three parallel pairs and three singletons. Reconstruction gives 30,400 projected orders for label 552 and 21,859 projected orders for label 935. Their union contains 40,355 orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Restrictions in the original order cover | 15,232 |
| Additional restriction witnesses | 24,357 |
| Earlier geometric exclusions | 524 |
| Two normalized pairs | 218 |
| One incoming pair | 24 |

The additional restrictions use 169 shape variants and 585 kernel references. Among the 140 determinant words of the homogeneous shape `000333-000000001010011`, 86 are excluded by midpoint inequalities. The remaining 54 have 55 possible circular layouts. The verifier checks coverage of these layouts and the rational bounds on every tree. The proofs use 57 nodes and 55 contradictory leaves. [Shared-side verifier](../homogeneous-pair-cells/branch_replay.py)

| Determinant word with multiple layouts or nodes | Layouts | Nodes | Contradictory leaves |
| --- | ---: | ---: | ---: |
| [5011](../homogeneous-pair-cells/branch-000333-000000001010011-5011.json.gz) | 1 | 2 | 1 |
| [21147](../homogeneous-pair-cells/branch-000333-000000001010011-21147.json.gz) | 1 | 2 | 1 |
| [304379](../homogeneous-pair-cells/branch-000333-000000001010011-304379.json.gz) | 2 | 2 | 2 |

Run the following command from the repository root to regenerate the census, verify each restriction and replay all 155 additional kernel references.

```sh
python3 research/three-pair-sign-552-935/replay.py --workers 4
```
