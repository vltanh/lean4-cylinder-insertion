# Five straddled axes with two specified parallel pairs

At clearance at least $d_0=7653/10000$, suppose a parallel pivot pair straddles five axes. Two of those axes have a common direction. The other two outsiders cannot have a common direction and the same crossing sign at all four of their crossings with the pivot. Here all outsiders have directions distinct from the pivot. The certificate permits equality of further directions.

Use the coordinates of the [six-outsider proof](six_outsiders.md). The pivot feet are $(\pm\sin h,\cos h,0)$ with direction $z$. With $n=(\cos a,\sin a,0)$ and $v=(\sin a,-\cos a,0)$, an outsider has direction and foot
$$
 u=\sin b\,v+\cos b\,z,\qquad p=\sin f\,n+s\cos f\,(n\times u).
$$
Here $s=\pm1$, $0<b<180^\circ$, and $-90^\circ\le f\le90^\circ$. Orient each outsider so that $\cos a\ge0$. A parallel outsider pair uses the same $a,b$ and independent foot phases and branch signs.

The [capacity bound](README.md) places the five straddled axes on two branches of sizes three and two and puts $h\ge63.25^\circ$. Reflect in the equatorial plane if necessary so that the positive branch contains three. This reflection exchanges the branches and preserves the bearing. Two straddled feet in a parallel group cannot lie on the same branch because $|f|<14^\circ$ and their azimuths would differ by less than $28^\circ$. The parallel group thus supplies one axis on each branch.

For either homogeneous outsider, its projection on $n$ is $\sin f$. It must lie beyond both pivot projections by at least $d_0$, giving
$$
 |\sin f-\cos h\sin a|\ge d_0+\sin h\cos a .
$$
Both homogeneous endpoints must satisfy this inequality on the same side. Reflection in the $yz$-plane swaps the two pivot feet and maps $(a,b,f,s)$ to $(-a,b,-f,s)$, so we may take $0\le a\le90^\circ$ for their common bearing. For two parallel outsiders with these same directions, their foot dot is $\sin f_i\sin f_j+s_i s_j\cos f_i\cos f_j$. Their foot chord must reach the clearance.

The [checker](grouped_five.cpp) constructs candidate pairs of boxes with these shared direction coordinates. It chooses a straddled parallel pair and a homogeneous parallel pair, then looks for two further positive and one further negative straddled boxes compatible with both pairs and each other. A positive box cannot be used twice because its total bearing and phase width is less than $44^\circ$ and the same-branch separation bound exceeds $44.98^\circ$. Boxes of opposite branches may coincide. The closed boxes for a shared direction have a common representation even at bin boundaries.

Each coarse candidate is subdivided. A child fails if its pivot constraint is violated, its shared direction intervals are disjoint, or it fails a pair clearance check. A coarse candidate is excluded only if every admissible child fails. For pair tests involving a straddled box the absolute bearing difference is at most $131^\circ$ and the absolute phase difference is at most $104^\circ$. Thus the meridional and sampled-point inequalities of the six-outsider checker apply over these wider boxes as well. For the two homogeneous axes the verifier uses the parallel chord bound directly. Half-widths below $63^\circ$ are already excluded by capacity. All 27 remaining one-degree bins are covered, including width $180^\circ$.

Run `python3 research/straddled-outsiders/check_grouped_five.py --workers 2` from the repository root.
