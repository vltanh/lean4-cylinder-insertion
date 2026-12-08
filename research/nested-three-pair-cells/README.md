# Seven sign classes with three nested parallel pairs

At octagonal clearance the partition $2+2+2+1+1+1$ excludes primary labels 126, 352, 471, 660, 798, 821 and 931. Once the previous geometric exclusions and transferred angular inequalities have been applied, 34 distinct determinant orders remain. All have the following arrangement. Pair $B$ straddles both other pairs $X,Y$ and no singleton. Pair $X$ straddles $Y$. The three singleton feet are exterior to $B$. Straddling means that the two pivot endpoint projections bracket a foot on the common normal of the two directions. [Order index](certificates.json) · [Restriction witnesses](restrictions.json.gz)

| Singletons straddled by $Y$ | Singletons straddled by $X$ | Exterior split at $B$ | Remaining orders | Primary labels using this case |
|---:|---:|:---:|---:|---|
| 3 | 0 | 1 + 2 | 28 | 352, 660, 798, 931 |
| 2 | 0 | 1 + 2 | 2 | 126 |
| 2 | 1 | 0 + 3 | 4 | 471, 821 |

## Widths and signs

Use the meridional coordinates of the straddled-outsider proof at $B$, with one common half-width $h$. A straddled foot has phase $f$ with $|f|<14^\circ$. The two feet of a straddled parallel pair occupy opposite branches because the diameter of either allowed arc is less than the clearance. Orient the two axes alike and denote their phases by $f_+, f_-$. Their angular separation is $180^\circ-|f_++f_-|$. Their bearing and inclination are identical. [Coordinates and branch bound](../straddled-outsiders/README.md)

Each incoming straddling pair forces the bracketed pair to have width above $152^\circ$. Pair $Y$ has two incoming pairs, which force its width above $161.25^\circ$. If a pair this wide straddles exactly two outsider feet, its width is strictly between $161.25^\circ$ and $174^\circ$. This last test applies to $X$ when $X$ straddles only the two $Y$ endpoints, and to $Y$ when it straddles two singletons. For $X$ with an additional straddled singleton the proof uses only the $152^\circ$ floor. Since $B$ straddles both $X$ and every $Y$ foot while $X$ straddles each $Y$ foot, the nested-pair sine inequality gives $\sin D_{BX}<0.4845\sin D_{BY}$ for the direction angles. [Exterior sign counts](../straddled-outsiders/outside_occupancy.md) · [Capacity bounds](../straddled-outsiders/exterior_capacity.md) · [Sine inequality](../two-pair-refinement/nested_pivots.md)

Any straddle at $B$ requires $h>49^\circ$. A split of 1 + 2 has a positive exterior foot, hence $h>76^\circ$. In the 0 + 3 case all three exterior feet are negative for $h<76^\circ$. The replay uses the negative-exterior cover there and the cover of both signs for every band from $76^\circ$ through $90^\circ$. Its one-degree bands are closed at both ends. It tests the unordered exterior count so either choice of midpoint at an antipodal pair is included. [Bearing enclosures](../straddled-outsiders/paired_orders.md) · [Determining the sign count](../straddled-outsiders/exterior_signs.md)

## Interval and catalogue replay

In the two-by-two block of $X/Y$ crossings, changing the $X$ endpoint reverses the sign and changing the $Y$ endpoint preserves it. A singleton straddled by either pair has opposite signs toward its two cooriented endpoints. The remaining singletons have equal signs toward those endpoints. The checker enforces both counts and tests the distances between all singletons. It tries every placement of the pairs and of the singleton boxes, sorting only interchangeable singleton roles. When a direction interval is bisected, both endpoints of a parallel pair use the same closed child. A partial-tuple test may stop early and retain a box. A surviving complete tuple at the resolution limit makes the replay fail. [Integer interval checker](nested.cpp)

The primary reconstruction gives 4,970 distinct projected orders. Original restriction rows account for 1,708 and this archive supplies 3,002 further transfers. Cyclic straddles remove 214. Nine orders use earlier geometric exclusions and three use the two-straddled-singleton proof. The 34 nested orders in the table account for the rest. One angular kernel is new to the two preceding catalogues and is replayed in rational linear arithmetic. [Earlier order cover](../order-cover/README.md) · [Two-straddled-singleton proof](../three-pair-order-extension/README.md)

Run from the repository root.

```sh
python3 research/nested-three-pair-cells/replay.py --workers 4
```
