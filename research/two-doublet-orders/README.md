# Three determinant orders of sign label 898

Sign label 898 has two parallel pairs and five singleton directions. Three full seven-direction orders are impossible at the insertion clearance.

| Grouped sign pattern | Determinant word |
| --- | ---: |
| `1233333-200002022320101011100` | 7651465747 |
| `1233333-200022023220001010101` | 8772451004 |
| `1233333-200022023220001010101` | 9309321916 |

Each order specifies all 35 triple-determinant signs. The [two-doublet checker](../two-doublet-coverage/replay.py) generates the angular inequalities for the whole group pattern, adds the joint cosine inequalities for split doublets (option `S`), and verifies infeasibility in rational linear arithmetic. The exclusions cover every foot sector and all direction angles in each listed order.

The computer search had retained 18 orders of label 898 before these checks. The three exclusions leave 15 candidates in that search. Label 898 remains open.

Run `python3 research/two-doublet-orders/check_orders.py` from the repository root to replay all three exclusions.

Two further orders of 898, two orders of 187 and one order of 181 contain an impossible restriction to five directions. Thirteen candidates of 898 survive the combined checks. [Restricted orders](restrictions.md)
