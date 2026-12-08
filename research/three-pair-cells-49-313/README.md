# Three-pair cells 49 and 313

The [order archive](certificates.json) and [restriction records](restrictions.json.gz) use the six-group frame enumeration from the three-pair order cover. Cell 49 contains 17,976 orders and cell 313 contains 21,269. Their union has 27,341 distinct determinant orders. Each restriction matches an exact angular kernel or one of the 52 homogeneous direction words of shape `000333-000000001010001`.

The [homogeneous word registry](../homogeneous-pair-cells/words.json) records 32 direct midpoint contradictions and 20 subdivided half-side certificates. Nineteen words have one archived circular layout. Word 34043 requires two layouts, with singleton cut indices `[2,0,0]` and `[3,0,0]`. Each layout gives a contradiction without branching on a half-side interval. The verifier checks the exact linear midpoint constraints outside the union of the archived layouts.

Run the complete replay from the repository root.

```sh
python3 research/three-pair-cells-49-313/replay.py --workers 4
```
