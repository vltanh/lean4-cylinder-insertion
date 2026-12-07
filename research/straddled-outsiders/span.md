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
