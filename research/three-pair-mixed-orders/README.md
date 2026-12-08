# Three-pair cells 135, 449 and 858

At octagonal clearance the partition $2+2+2+1+1+1$ excludes primary sign labels 135, 449 and 858. Cell 135 combines three earlier geometric cases. In its 9,579 determinant orders, 28 use the two-normalized-pair theorem, 16 use the one-incoming-pair theorem and two use the nested-pair theorem with two straddled singletons and an exterior split of one and two. Other geometric exclusions account for 91 orders. The other 9,442 orders transfer to certified restrictions. [Normalized pairs and incoming pairs](../exterior-two-singletons/README.md) · [Nested pairs](../nested-three-pair-cells/README.md)

Cells 449 and 858 share 45 terminal words of the homogeneous shape `000333-000000000001101`. Twenty-eight words have midpoint exclusions. Sixteen admit a contradiction following initial interval enclosures. Word 320384 requires a subdivision with 16 terminal contradictions. Ten additional canonical cases for 449 reduce to the two-normalized-pair theorem. Each transfer to a homogeneous word uses all six groups. [Homogeneous verifier](../homogeneous-pair-cells/README.md) · [Order transfers](restrictions.json.gz)

The reconstruction gives 9,579 orders for 135, 30,534 for 449 and 28,972 for 858. Their union contains 57,181 distinct orders.

| Exclusion | Distinct orders |
|---|---:|
| Original order-cover restrictions | 23,757 |
| Restrictions in this archive | 32,906 |
| Earlier geometric exclusions | 461 |
| Two normalized pairs | 39 |
| One incoming pair | 16 |
| Nested pairs | 2 |

The archive contains 32,906 additional restriction rows, 150 variants and 440 kernel references. The replay checks the 45 new homogeneous kernels directly and identifies the other 395 in earlier archives. The source reconstruction verifies every order transfer and applies the indicated geometric exclusions to any remaining order. [Order index](certificates.json) · [Earlier shared orders](../three-pair-shared-orders/README.md)

Run from the repository root.

```sh
python3 research/three-pair-mixed-orders/replay.py --workers 4
```
