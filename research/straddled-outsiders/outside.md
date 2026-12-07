# Every wide parallel pair straddles an outsider

In a packing of nine tangent axes at clearance at least $d=7653/10000$, every parallel pair of foot width at least $152^\circ$ with seven outsiders of directions distinct from the pivot straddles at least one outsider. Other outsiders can be parallel to each other. The result includes an antipodal pair and equality at the octagonal clearance.

In particular, a doublet straddled by another pair must itself straddle a different outsider. Its two feet have absolute projected heights at most $1-d$ on the incoming common normal. They occupy opposite arcs of radius $\arcsin(1-d)$ about the perpendiculars, since the greatest within-arc chord is $2(1-d)<d$. Its width is therefore at least $180^\circ-2\arcsin(1-d)>152^\circ$. A doublet that straddles nobody must have width below $152^\circ$. In the octagonal-clearance problem, the [minor-arc width normalization](../foot-triangle-cells/cap_catalogue.md) can then shrink its width to $45^\circ$ while preserving its signed constraints.

## Outside configurations

Write the pivot direction as $z$ and its feet as $c b\pm s v$, where $c=\cos h$, $s=\sin h$, $76^\circ\le h\le90^\circ$, and $b,v$ are orthogonal horizontal unit vectors. For an antipodal pivot take either perpendicular midpoint direction $b$. Orient $z$ so that $(b,v,z)$ is positive. Orient the outsider direction $u$ so $n=(z\times u)/\lVert z\times u\rVert=\cos\alpha\,b+\sin\alpha\,v$ with $|\alpha|\le90^\circ$. An outsider lies above both pivot projections or below both when the pivot does not straddle it. Write $\sigma=+1$ or $-1$ respectively. Its signed height satisfies
$$
\sigma p\cdot n\ge d+\sigma c\cos\alpha+s|\sin\alpha|.
$$
In particular $s|\sin\alpha|\le1-d+c<\sin76^\circ\sin40^\circ$, so $|\alpha|<40^\circ$. The signed height is positive. After inverting all feet of the negative-sign subgroup when testing its internal distances, either subgroup is described by
$$
p=\cos\psi\,n+\sin\psi\,(n\times u),\qquad
\cos\psi+\cos(H+|\alpha|)\ge d.
$$
Here the effective width is $H=180^\circ-h$ for the positive subgroup and $H=h$ for the negative subgroup. Inversion does not change distances within one subgroup. Also $|\psi|<65^\circ$ because $\cos\psi\ge d-\cos76^\circ>\cos65^\circ$. The domain shrinks as $H$ increases, since $76^\circ\le H\le104^\circ$ and $|\alpha|<40^\circ$.

## Finite packing bounds

| Effective width $H$ at least | Number of outsiders excluded in one subgroup | Certificate |
|---:|---:|---|
| 76° | 6 | 2,496 boxes |
| 80.625° | 5 | 1,944 boxes |
| 86.5625° | 4 | 1,320 boxes |
| 93.4375° | 3 | 2,256 boxes |
| 99.375° | 2 | one bearing–phase bound |

The [Python driver](check_outside_graph.py) uses rational sine enclosures at multiples of $1/32$ degree. In a closed bearing bin the smallest $|\alpha|$ gives the largest allowed $|\psi|$. The driver rounds this upper phase outward on an eighth-degree grid. At $H=99.375^\circ$ it bounds $|\alpha|+|\psi|$ in every closed sixteenth-degree bearing bin by less than $44.98^\circ/2$. Two points in this subgroup would have $|\alpha_i-\alpha_j|+|\psi_i-\psi_j|<44.98^\circ$, contrary to the [meridional transport bound](README.md).

For the first four rows it also covers every inclination $\angle(z,u)\in[0,180^\circ]$. With $f=90^\circ-\psi$, each outsider has the positive-branch form $p=\sin f\,n+\cos f\,(n\times u)$ used by the [shared pairwise interval checker](six_outsiders.cpp). All bounds in that checker apply to this phase interval: the transport equation uses the phase difference, and the chord, common-normal and point-on-line tests use the actual trigonometric coordinates. In the transport tangent comparison its positive test angles stay below $90^\circ$ because $|f_i-f_j|<130^\circ$. The sum of a box's bearing and phase widths is below $44^\circ$, so a single box cannot hold two compatible points. A graph edge joins two boxes unless the shared checker excludes the pair. This includes the parallel-direction case through the chord, transport and sampled-point tests.

The [clique checker](outside_graph.cpp) colors each current candidate graph greedily, forming independent color classes. A clique can use at most one vertex of each color. The search considers vertices in reverse color order and recurses on their still-available neighbors. Once the remaining prefix has fewer colors than the requested clique size, it cannot contain that clique. Each of the four graphs excludes its listed count.

When $h\le80.625^\circ$, at most five outsiders have negative sign and at most one has positive sign. For $80.625^\circ\le h\le86.5625^\circ$ the bounds are four and two. For $h\ge86.5625^\circ$ each subgroup contains at most three. Thus a seventh outsider cannot lie outside the pivot projections in any width range.

Run from the repository root with a C++17 compiler and Python assertions enabled.

```sh
python3 research/straddled-outsiders/check_outside_graph.py --workers 3
```
