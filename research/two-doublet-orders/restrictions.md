Five additional seven-direction determinant orders contain an impossible five-direction subconfiguration. Direction indices are zero based. Each row retains groups 0, 1, 2, 5 and 6. In each original shape these retain both parallel pairs and three singletons.

| Label | Original group shape | Full words | Restricted shape | Restricted word |
| ---: | --- | --- | --- | ---: |
| 181 | `1233333-200002022320101111100` | 11980249619 | `12333-2002032010` | 413 |
| 187 | `1233333-200022023021101010110` | 3732113802, 3732113806 | `12333-2022002010` | 500 |
| 898 | `1233333-200002022320101011100` | 11980249747, 11980315283 | `12333-2002032010` | 413 |

The sign pattern restricts by deletion. Triple determinants retain their signs, and their bit positions follow increasing triple support masks. Reversing all group directions complements the restricted word and preserves every paired direction sign. The repository's two-doublet checker rejects each restricted order using split-cap bounds and side-order comparisons (options `SO`). All three sign labels remain open. For label 898 the two exclusions leave 13 of the original 18 candidate orders after the three exclusions in `check_orders.py`.

Run `python3 research/two-doublet-orders/check_restrictions.py` from the repository root.
