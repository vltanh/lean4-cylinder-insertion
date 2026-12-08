# At most five exterior axes at a wide parallel pair

At clearance at least $7653/10000$, a parallel pair with tangency feet at least $152^\circ$ apart has at most five exterior axes of other directions. In a nine-axis packing with this direction of multiplicity two, the pair must straddle at least two of the seven other axes. At widths in $[152^\circ,161.25^\circ]$ or $[174^\circ,180^\circ]$ it must straddle at least three.

Write $h$ for half the width. On either side of the pivot segment, the [exterior coordinates](outside.md) give a bearing $\alpha$, inclination $b$ and phase $\psi$, with
$$
 \cos\psi+\cos(H+|\alpha|)\ge7653/10000.
$$
The effective width $H$ is $h$ for negative outsiders and $180^\circ-h$ for positive outsiders. The bounds $|\alpha|<40^\circ$ and $|\psi|<65^\circ$ hold. Inverting the feet of the negative subgroup preserves its internal distances. Both subgroups can therefore be tested with the same signs and phase $f=90^\circ-\psi$ in the [pair-clearance formulas](six_outsiders.md). Increasing $H$ shrinks the permitted domain since $H+|\alpha|$ stays between $76^\circ$ and $144^\circ$.

| Effective width | Maximum number on this side |
| --- | --- |
| $H\ge76^\circ$ | 3 |
| $H\ge87^\circ$ | 2 |

The positive side always has $H\ge90^\circ$, so the two counts sum to at most five. For $h\le80.625^\circ$, the positive side has at most one outsider by the [two-point bound](outside.md). For $h\ge87^\circ$, both sides have at most two.

The [driver](check_exterior_capacity.py) generates the closed boxes covering each starting domain using the existing rational sine table and exterior phase bounds. The [checker](exterior_capacity.cpp) discards a box only when its largest possible $\sin f+\cos(H+|\alpha|)$ is below a downward rounding of the clearance. It applies the common-normal, foot-chord, sampled-point, transport and product comparisons to test the remaining pairs. Here bearings differ by less than $80^\circ$ and phases differ by less than $130^\circ$, within the range of the transport comparison. The product identity applies with unrestricted phase. Two outsiders sharing a direction are covered by the foot-chord bounds in these tests.

Each box has bearing width plus phase width below $44^\circ$, and hence cannot hold two outsiders in this subgroup by the same-branch transport inequality. The checker enumerates all cliques of the required size in the graph of possible box pairs. In a candidate clique, it bisects the widest coordinates with two closed children. A child is eliminated by the exterior domain test or by incompatibility with one of the other boxes. If both children survive, both must eventually be excluded. Reaching the resolution limit with a surviving tuple fails the replay. All angle divisions use the finer integer grid and the driver compiles with undefined-behavior checks.

Run from the repository root with Python assertions enabled.

~~~sh
python3 research/straddled-outsiders/check_exterior_capacity.py --workers 2
~~~
