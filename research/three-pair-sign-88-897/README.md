# Three-pair cells 88 and 897

At clearance $2\sin(\pi/8)$, primary sign labels 88 and 897 exclude every arrangement with three parallel pairs and three singletons. The two labels have 18,725 and 20,552 projected orders respectively. Their union contains 27,373 orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Restrictions in the original order cover | 2,922 |
| Additional restriction witnesses | 24,136 |
| Earlier geometric exclusions | 295 |
| One incoming pair | 12 |
| Two normalized pairs | 8 |

The 24,136 additional restrictions use 140 shape variants and 468 kernel references. The replay checks 81 additional kernel references. Ten use earlier rational verifiers. The other 71 represent words of the full homogeneous shape `000333-000000001010110`. Midpoint inequalities exclude 50 words. The shared spherical side identities exclude the other 21. The table lists the words requiring multiple nodes or layouts. For word 110084 the verifier first rules out every layout outside the two named cases, then checks both. [Homogeneous verifier](../homogeneous-pair-cells/branch_replay.py)

| Determinant word | Circular layouts | Nodes | Contradictory leaves |
| --- | ---: | ---: | ---: |
| [4627](../homogeneous-pair-cells/branch-000333-000000001010110-4627.json.gz) | 1 | 27 | 11 |
| [34323](../homogeneous-pair-cells/branch-000333-000000001010110-34323.json.gz) | 1 | 180 | 64 |
| [34331](../homogeneous-pair-cells/branch-000333-000000001010110-34331.json.gz) | 1 | 210 | 74 |
| [110084](../homogeneous-pair-cells/branch-000333-000000001010110-110084.json.gz) | 2 | 2 | 2 |
| [125964](../homogeneous-pair-cells/branch-000333-000000001010110-125964.json.gz) | 1 | 219 | 77 |

Run the following command from the repository root to regenerate both order censuses and check the archive.

```sh
python3 research/three-pair-sign-88-897/replay.py --workers 4
```
