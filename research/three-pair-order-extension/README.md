# Eight further cells with three parallel pairs

At clearance $2\sin(\pi/8)$, a configuration of nine axes with parallel multiplicities $2+2+2+1+1+1$ cannot have any of the following eight primary sign labels. The order count includes every placement of the three pairs that survives the homogeneous-eight and projection tests. Different labels can have some orders in common.

| Label | Projected orders |
|---:|---:|
| 205 | 7,400 |
| 286 | 1,558 |
| 742 | 1,208 |
| 751 | 6,395 |
| 874 | 14,740 |
| 962 | 8,308 |
| 1019 | 1,257 |
| 1020 | 7,005 |

There are 47,541 distinct orders in the union. The published order cover already supplies 6,089 restriction witnesses and its geometric theorems exclude another 611 orders. The accompanying archive supplies 40,800 additional restrictions. The two-singleton calculation below excludes the remaining 41. [Prior order cover](../order-cover/README.md) · [Additional restrictions](restrictions.json.gz) · [Certificate index](certificates.json)

## Transferred exclusions

Each restriction in the archive specifies the retained groups, a variant and a geometric kernel. The checker validates the width floors, endpoint choices, crossing signs and determinant word using the transfer verifier. Of the 580 kernel references, 554 occur in the prior order cover. The replay checks the other 26 independently. Eight use the homogeneous midpoint proof. These transfers require all six groups and all nine feet, with each of the three pairs having only homogeneous crossings. The checker enforces these hypotheses before allowing any such transfer. For label 874 all 14,740 orders have restriction witnesses. [Transfer rules](../three-doublet-transfer/README.md) · [Homogeneous midpoint proof](../homogeneous-pair-cells/README.md)

## Two singleton axes between a pair of pivot projections

Suppose the pivot pair $P$ straddles two of the three singleton axes and no pair. The pair $A$ straddles nobody. The pair $Q$ straddles at least one singleton and no other pair. Suppose the determinant order at $P$ gives exterior sign counts 2 and 3. Write $h$ for the half-width of $P$, measured in degrees.

Positive exterior feet project above both pivot feet on the common normal oriented toward the pivot midpoint, and negative exterior feet project below both. Having feet of both exterior signs forces a pivot width above 152 degrees. The exterior capacity bounds then give $80.625<h<87$ and allow at most two positive feet. In particular, the split consists of two positive feet and three negative feet. The two $A$ feet have a common sign, as do the two $Q$ feet. They must be on opposite sides, and the third singleton is negative. The two assignments of side to pair are both allowed. [Sign counts](../straddled-outsiders/exterior_signs.md) · [Exterior capacities](../straddled-outsiders/exterior_capacity.md)

Normalize the width of $A$ to $45$ degrees using the short-arc replacement. This move preserves the signed clearances. The width of $Q$ exceeds $99$ degrees, since straddling requires the two endpoint projections to differ by at least $2$0.7653$$. The positive and negative placements are covered in mixed meridional coordinates. Reflection lets the first straddled singleton use the positive branch, and its companion can use either branch. If both use the positive branch, they can be enumerated in index order because the search imposes the same constraints on each. Both phases of $Q$ vary independently at their common bearing and inclination. [Width normalization](../straddled-outsiders/outside.md) · [Coordinate bounds](../straddled-outsiders/two_incoming.md)

For each pair of placements, all four crossings between the pairs must have one sign, and the two crossings from $A$ to each singleton must have one sign. The verifier allows either sign independently on each crossing from $Q$ to a singleton and checks clearance between each pair of singletons. All these comparisons use closed interval enclosures. The verifier subdivides the resulting products on their widest remaining independent coordinate. Every one-degree band from 80 through 87 is exhausted at the relaxed clearance $0.7653$. [Interval verifier](../straddled-outsiders/wide_layout.cpp)

Run from the repository root with Python assertions enabled. The command replays the additional kernels, reconstructs the eight primary cells and checks the seven half-width bands. The inherited certificates have a separate replay in the prior order cover.

```sh
python3 research/three-pair-order-extension/replay.py --workers 4
```
