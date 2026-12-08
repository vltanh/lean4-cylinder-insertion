# Width of a parallel pair straddling four or five axes

In a nine-axis packing tangent to the unit sphere with pairwise clearance at least
$7653/10000$, a parallel pair that straddles four other axes has foot separation
strictly greater than $124^\circ$. If it straddles five, its foot separation is
strictly greater than $136^\circ$. Straddling refers to the other foot lying between
the pivot feet on their common normal. Other axes may be parallel to one another.

Write $h$ for half the foot separation. The [meridional capacity bound](README.md#three-per-branch)
shows that each branch contains at most three straddled outsiders. Two on one branch
require $h\ge51.75^\circ$ and three require $h\ge63.25^\circ$. Thus, for a four-set
with $h\le62^\circ$, the only possible split is two on each branch. A five-set splits
three and two. Reflection in the horizontal plane of the pivot exchanges the branches
and preserves every clearance, so its three-member branch may be taken as positive.

The [width-band replay](check_width_bands.py) covers all integer-start closed
half-width bins from $[51,52]$ through $[61,62]$ for four outsiders and
from $[63,64]$ through $[67,68]$ for five. It uses the signed bearing,
inclination and phase boxes of the [six-outsider proof](six_outsiders.md).
For each positive edge or triangle, the checker intersects the opposite-branch
neighbor sets of all its vertices. It enumerates every edge on that intersection.
The two positive boxes are distinct within their branch, as are the two negative boxes.
Opposite branches may use the same initial box. Every candidate is refined using
the pivot and pair inequalities until all of its closed children are excluded.
A surviving box at the resolution limit fails the replay.

| Straddled outsiders | Half-width bins | Coarse tuples | Refinement nodes |
| ---: | ---: | ---: | ---: |
| 4 | 11 | 3,373,040 | 78,849,530 |
| 5 | 5 | 9,998,551 | 77,954,877 |

Two additional tests use the [direction cap bounds](../direction-caps/README.md).
Four outsiders all within $1.375^\circ$ of the unoriented pivot would give six axes
in a cap of slope $1/40$, counting the pivot twice. Five outsiders within $7^\circ$
would give seven axes in a cap of slope $1/8$. The checker tests the upper inclination
in every box and verifies the two angle comparisons by rational arithmetic.

## Two parallel pairs straddling the same five axes

At octagonal clearance $d=2\sin(\pi/8)$, two parallel pairs in distinct directions
cannot both straddle the remaining five axes. Coorient the two members of each pair
and use a single unit common normal $n$ to compare the two pairs. If the $2\times2$
block of crossing signs is nonconstant, a row or a column contains both signs.
The corresponding pair then straddles a sixth outsider, contrary to the
[six-outsider exclusion](six_outsiders.md).

For a constant block, orient $n$ so all four height differences from the first pair
to the second are at least $d$. If the two foot midpoints are $m_A,m_B$, averaging
these differences gives
$$
d\le (m_A-m_B)\cdot n\le \cos h_A+\cos h_B.
$$
Here both half-widths exceed $68^\circ$. Their cosine sum is strictly below
$2\cos(67.5^\circ)=d$. This excludes both choices of the common crossing sign.

The same midpoint inequality excludes a constant-sign block whenever one pair
straddles four outsiders and the second pair has width at least $152^\circ$.
In this case $h_A>62^\circ$ and $h_B\ge76^\circ$, so their cosine sum is below
$\cos 60^\circ+\cos 75^\circ=1/2+(\sqrt6-\sqrt2)/4<0.76<d$.

Run from the repository root with Python assertions enabled.

```sh
python3 research/straddled-outsiders/check_width_bands.py --workers 4
```
