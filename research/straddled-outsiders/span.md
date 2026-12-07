# Bearing span on one meridional branch

For two straddled outsiders on the same branch, their outward common normals differ by at least $17.5^\circ$. For three on the same branch, their smallest enclosing arc has length at least $43.125^\circ$. Narrower pivot pairs give stronger bounds. For example, a pivot width at most $150^\circ$ gives a three-outsider span of at least $62.625^\circ$. All the normals have bearings in $(-41^\circ,41^\circ)$, so their enclosing span equals the largest of their pairwise angular distances. [Meridional coordinates and transport](README.md)

Use $\alpha_i$ for a bearing and $\phi_i$ for the corresponding phase. Order the bearings increasingly. Two consecutive outsiders on the same branch must satisfy

$$
\alpha_j-\alpha_i+|\phi_j-\phi_i|>g,\qquad g=44.98^\circ .
$$

The [checker](check_span.py) uses the same closed bearing and phase strips as the capacity proof at each pivot half-width. For a strip write $[l,r]$ for its bearing range and $[u,v]$ for its phase range. It tests both original and sign-reversed phases.

For an increasing phase step ending in a strip $j$, a preceding strip $i$ must satisfy $l_i+u_i\le r_j+v_j-g$. The largest eligible $r_i$ gives a lower bound $l_j-\max r_i$ on the span. For three points there are two cases after a possible phase reversal. If the middle phase is a local maximum, the next strip $k$ must also satisfy $r_k-u_k\ge l_j-v_j+g$. Thus $\min l_k-\max r_i$ is a lower bound. If the phases are nondecreasing, the two steps telescope, giving $l_i+u_i\le r_k+v_k-2g$. These bounds permit each strip endpoint to vary independently. They therefore include configurations on the strip boundaries.

The checker sorts the strip endpoints once per phase sign and uses binary searches for the two extremal eligible bearings. It verifies [all tabulated rational bounds](span_constraints.py) at every half-width bin. A threshold equal to the actual width is covered by the last closed bin below that threshold. The optional argument `with_span=True` in the meridional constraint generator applies these bounds to the ordered common-normal rays.

```sh
python3 research/straddled-outsiders/check_span.py
```

## Intervals spanned by two sets of outsiders

Suppose each of two disjoint sets of outsiders at a pivot lies on a single meridional branch. The sets may use different branches. If they have two members each and their bearing intervals are disjoint or touch only at an endpoint, the pivot width is at least $116.75^\circ$. For sizes two and three, their intervals must overlap by at least $1.5^\circ$. For two triples the overlap is at least $21.25^\circ$. In particular, no bearing order can contain a monochromatic pair entirely before a monochromatic triple.

For each half-width bin, the [bidirectional checker](check_blocks.py) scans the strips in increasing bearing order. For a path of a given length it retains lower bounds on the minimum possible $\alpha+\phi$ and $\alpha-\phi$ at its endpoint, using the two admissible directions of the next phase step as in the capacity calculation. Successive points on the same branch occupy distinct strips, because even the full phase range of $28^\circ$ plus one bearing bin is smaller than $44.98^\circ$. The left endpoint of the first surviving bearing bin is therefore a lower bound $L_k$ on the last bearing of every path of length $k$. Repeating with $\alpha$ replaced by $-\alpha$ gives a lower bound $R_j$ on the negative of the first bearing of any path of length $j$.

The last bearing of the first path minus the first bearing of the second is at least $L_k+R_j$. The checker takes the minimum over all widths and both orders. For sizes two and three this gives $12/8$ degrees. For two triples it gives $170/8$ degrees. Each individual interval is longer than the required overlap by the single-branch span bounds. For two pairs the first half-width bin admitting $L_2+R_2\leq0$ starts at $467/8$ degrees, giving the stated full width. The optional argument `with_blocks=True` in the meridional constraint generator translates these bounds to the cyclic order of the outward normals.

```sh
python3 research/straddled-outsiders/check_blocks.py
```

The same endpoint calculation locates each path relative to the bearing of the difference between the two pivot feet. A same-branch triple has a bearing at least $10.625^\circ$ to each side of that direction. At pivot width at most $150^\circ$ it reaches at least $29.125^\circ$ to each side. The [full table](block_constraints.py) includes analogous pair bounds. The option `with_bisector=True` uses these cuts. If the pivot feet have azimuths $a,b\in[0,360]$, the directed difference of their unit vectors has azimuth $(a+b)/2+90\,\mathrm{sign}(a-b)$ modulo $360^\circ$. Subtracting this azimuth from the outward common-normal ray gives the signed bearing used in the scan.
