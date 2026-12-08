# Three-pair cells 176 and 289

At clearance $2\sin(\pi/8)$, primary cell 176 has 27,926 projected determinant orders and cell 289 has 29,363. The checker reconstructs 45,385 distinct orders in their union. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Exclusion | Distinct orders |
| --- | ---: |
| Original order-cover restrictions | 18,574 |
| Additional restrictions | 25,989 |
| Earlier geometric exclusions | 822 |

For the common homogeneous shape `000333-000000000011011`, 55 of the 94 determinant words contradict the midpoint inequalities directly. The other 39 use the shared-side verifier. For word 42643, the only possible singleton layout is $(0,0,4)$. Five rounds of rational angle bounds give a contradiction on the full layout. Word 523136 admits only $(0,0,0)$, and six rounds suffice. The replay checks each enclosure, the contradiction, and exhaustion of the possible layouts. [Shared-side proof](../homogeneous-pair-cells/README.md)

From the repository root, run

```sh
python3 research/three-pair-cells-176-289/replay.py --workers 4
```
