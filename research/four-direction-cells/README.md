# Four-direction restrictions with inherited widths

Each entry in [kernels.json](kernels.json) excludes every realization of that four-group pattern with the determinant word 5 or its complement 10. The clearance is at least $7653/10000$. The symbols 0, 1 and 2 denote parallel pairs with minimum foot separations of $45^\circ$, $99^\circ$ and $152^\circ$. A singleton has symbol 3. A lower width can be inherited from a group missing from the four-direction subset. The six edge digits follow lexicographic order of the pairs. Dividing a digit by two gives the role: zero for a constant sign, one for the first group straddling the second, and two for the reverse. Its low bit gives the sign for the first endpoints, with zero positive. Swapping the endpoints of an outer pair reverses its sign.

## Geometry

Use the [tetrahedron of four directions](../cyclic-doublets/README.md). The four directions have been cooriented to make their circuit positive. For any generic four directions the appropriate changes of orientation are the signs of the ordered complementary triple determinants, alternating by omitted position. This is exactly the circuit with determinant word 5 or 10 in the grouping ledger. One may then permute groups and group endpoints or send all feet to their antipodes. Replacing a missing group by its inherited width requires no new sign assumption.

On each triangular face, choose one boundary edge ray at azimuth zero. Choose the sense of angle measurement so that the second ray lies at $180^\circ-A_2$ and the third at $180^\circ+A_1$, where $A_k$ is the interior angle opposite ray $k$. The checker enforces the three angles of each triangle summing to $180^\circ$, the triangle and perimeter inequalities on the three face angles at each tetrahedron vertex, and the seven sine-product identities around cycles of faces. These identities express the common lengths of the six tetrahedral edges.

If another group straddles the current group on its first ray, every current foot has projection in $[-(1-d),1-d]$ there. Its azimuth lies in one of two arcs about the perpendiculars. Each arc has width less than $28^\circ$, so the endpoints of a parallel pair must occur in opposite arcs. Both assignments are tested, unless the second ray is an outgoing straddle. In that case the positive outer foot has projection at least $2d-1$ on the second ray. A foot in the opposite half-plane would have projection at most $1-d$, since this ray lies above the first. Thus the outgoing sign determines the assignment. If the first ray is an outgoing straddle, the two signed outward projections each exceed or equal $2d-1$. In a constant-sign block, an opponent of width $w$ has least favorable projection at most $\cos(w/2)$, giving lower bound $d-\cos(w/2)$ on the current signed projection. On each within-group pair the actual circular distance remains at least its inherited width.

Write $h_0,h_1$ for one pair's two projections on a fixed ray. Let $c=(h_0+h_1)/2$ and $v=(h_0-h_1)/2$. For a singleton use $v=0$. For feet at phases $a,b$ and ray $r$, the checker also computes
\[
c=\cos((a+b)/2-r)\cos((a-b)/2),\qquad
v=-\sin((a+b)/2-r)\sin((a-b)/2).
\]
Here $|c|\le\cos(w/2)$, and the smallest favorable projection of either sign $s=\pm1$ is $sc-|v|$. In a constant-sign block the signed sum of the two group centers is at least $d+|v_i|+|v_j|$. If $i$ straddles $j$, its signed half-difference satisfies $sv_i\ge d+|v_j|+|c_i+c_j|$. Both statements follow by taking extrema over the two endpoints in the original pairwise clearances. The verifier intersects these bounds with the individual signed distances and subdivides closed angle intervals. All trigonometric and interval comparisons use the same integer bounds as the three-pair cycle verifier. The node limit and a surviving box at the grid limit both cause failure.

At the insertion clearance one may make arbitrarily small generic rotations of the direction groups, keeping the signs and the within-group widths while preserving all cross-group clearances above $7653/10000$. Equality at the insertion threshold is therefore included. For fixed four-direction patterns with a prescribed generic determinant word, all the input conditions and trigonometric bounds are closed, and the same verification applies at $7653/10000$.

## Replay

The pattern `1133-002210` has two parallel pairs of width at least $99^\circ$ and two singletons. Group 0 straddles singleton 3, and group 1 straddles singleton 2. The four remaining blocks have the constant crossing signs specified by the pattern. The checker exhausts this six-axis case in 2,162,740 boxes, with maximum subdivision depth 71. Every larger configuration containing this signed restriction inherits the exclusion.

Three further patterns require widths of at least $152^\circ$ for their parallel pairs. The table gives the full interval search for each signed restriction.

| Pattern | Parallel pairs | Singletons | Boxes | Maximum depth |
| --- | ---: | ---: | ---: | ---: |
| `2233-201021` | 2 | 2 | 17,502 | 36 |
| `2233-201121` | 2 | 2 | 11,676 | 31 |
| `2333-012000` | 1 | 3 | 21,400 | 36 |

The [positive control](control.py) gives three splitters of one parallel pair. Its ten pair distances exceed $4/5$. The corresponding four-direction shape is `1333-223011`.

```sh
python3 research/four-direction-cells/restrictions.py --workers 4
python3 research/four-direction-cells/control.py
```

The finite search is deterministic and uses no seed. The standalone checker takes the pattern string followed by a box budget. The archive replay uses 100,000,000 boxes as the failure limit for each pattern.
