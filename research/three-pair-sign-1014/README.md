# Three-pair cell 1014

At clearance $2\sin(\pi/8)$, primary sign label 1014 excludes every arrangement with three parallel pairs and three singletons. Reconstruction gives 16,726 projected orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Restrictions in the original order cover | 1,934 |
| Additional restriction witnesses | 14,692 |
| Earlier geometric exclusions | 100 |

The additional restrictions use 41 shape variants and 150 kernel references. Among the 52 determinant words of the homogeneous shape `000333-000000000011001`, 18 are excluded by midpoint inequalities. The remaining 34 have 37 possible circular layouts. The verifier checks coverage of these layouts and the rational bounds on every tree. The proofs use 98 nodes and 60 contradictory leaves. [Shared-side verifier](../homogeneous-pair-cells/branch_replay.py)

| Determinant word with multiple layouts or nodes | Layouts | Nodes | Contradictory leaves |
| --- | ---: | ---: | ---: |
| [6252](../homogeneous-pair-cells/branch-000333-000000000011001-6252.json.gz) | 1 | 13 | 6 |
| [15609](../homogeneous-pair-cells/branch-000333-000000000011001-15609.json.gz) | 1 | 26 | 10 |
| [15867](../homogeneous-pair-cells/branch-000333-000000000011001-15867.json.gz) | 2 | 2 | 2 |
| [31200](../homogeneous-pair-cells/branch-000333-000000000011001-31200.json.gz) | 1 | 25 | 10 |
| [33124](../homogeneous-pair-cells/branch-000333-000000000011001-33124.json.gz) | 2 | 2 | 2 |
| [278011](../homogeneous-pair-cells/branch-000333-000000000011001-278011.json.gz) | 2 | 2 | 2 |

Run the following command from the repository root to regenerate the census, verify each restriction and replay all 54 additional kernel references.

```sh
python3 research/three-pair-sign-1014/replay.py --workers 4
```
