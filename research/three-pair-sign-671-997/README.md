# Three-pair cells 671 and 997

At clearance $2\sin(\pi/8)$, primary sign labels 671 and 997 exclude every arrangement with three parallel pairs and three singletons. Reconstruction gives 23,577 projected orders for label 671 and 37,700 for label 997. Their union contains 49,373 orders. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Proof | Distinct orders |
| --- | ---: |
| Restrictions in the original order cover | 31,449 |
| Additional restriction witnesses | 17,200 |
| Earlier geometric exclusions | 724 |

The additional restrictions use 86 shape variants and 342 kernel references. The replay verifies four further references through the existing half-side and projective four-direction checkers. It also verifies 78 determinant words of the homogeneous shape `000333-000000000011010`. The midpoint inequalities exclude 49 words. Each of the 31 circular layouts for the other 29 words is excluded within its initial angular ranges. Two words have two possible layouts. The verifier checks that the named layouts cover every choice in each word. [Word 99076](../homogeneous-pair-cells/branch-000333-000000000011010-99076.json.gz) · [Word 229892](../homogeneous-pair-cells/branch-000333-000000000011010-229892.json.gz) · [Shared-side verifier](../homogeneous-pair-cells/branch_replay.py)

To regenerate both order censuses and replay the restriction witnesses and all 82 additional kernel references, run the following command from the repository root.

```sh
python3 research/three-pair-sign-671-997/replay.py --workers 4
```
