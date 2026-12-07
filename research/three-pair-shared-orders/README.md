# Three-pair cells 573 and 749

At octagonal clearance, the partition $2+2+2+1+1+1$ is excluded for primary sign labels 573 and 749. Reconstructing all primary determinant orders from the switching classes gives 24,988 distinct orders for 573 and 21,376 for 749. The two cells share 11,904 orders.

| Exclusion | Label 573 | Label 749 | Across both labels, counted once |
|---|---:|---:|---:|
| Original order-cover restrictions | 460 | 7,690 | 8,150 |
| New restrictions to earlier kernels | 24,394 | 13,526 | 26,150 |
| New restrictions to half-side word 292 | 4 | 4 | 4 |
| New restrictions to 27 homogeneous words | 104 | 104 | 104 |
| Earlier geometric exclusions | 26 | 42 | 42 |
| Six negative exterior feet | 0 | 10 | 10 |
| Total | 24,988 | 21,376 | 34,460 |

The new restrictions use 31 variants and 138 kernel references. Of these references, 110 occur in the earlier archives listed in the replay. One further reference is the rational half-side kernel for word 292 of shape `02333-0000000001`. The remaining 27 are words of the full homogeneous three-doublet shape `000333-000000000001100`. They account for 104 restrictions and use all six groups. The checker verifies each transfer by its mask, permitted sign changes and group relabeling. The homogeneous kernel registry supplies a midpoint exclusion for 17 words and a rational branch certificate for 10. [Order index](certificates.json) · [Transfers](restrictions.json.gz) · [Homogeneous kernel replay](../homogeneous-pair-cells/README.md) · [Negative exterior feet](../negative-exterior-pairs/README.md)

Run from the repository root to reconstruct both cells, check each transfer and replay the 28 additional kernel references.

```sh
python3 research/three-pair-shared-orders/replay.py --workers 4
```
