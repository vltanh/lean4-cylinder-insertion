# Outsiders lying outside a wide parallel pair

In a nine-axis packing of clearance $d=7653/10000$, a parallel pair of width in $[165.25^\circ,173.125^\circ]$ or $[179.5^\circ,180^\circ]$ straddles at least one outsider. This includes every antipodal pair.

For a parallel pair of width $2h\ge152^\circ$, write its feet as $c b\pm s v$ with $c=\cos h$ and $s=\sin h$. For an outsider of a distinct direction orient the common normal as $n=\cos\alpha\,b+\sin\alpha\,v$ with $|\alpha|\le90^\circ$. An outsider whose foot lies outside the two projected pivot feet has sign $\sigma=+1$ when above both and $-1$ when below both. Its signed height satisfies
$$
\sigma p\cdot n\ge d+\sigma c\cos\alpha+s|\sin\alpha|.
$$
The right side is positive since $c\le\cos76^\circ<d$. Also $s|\sin\alpha|\le1-d+c<\sin76^\circ\sin41^\circ$, so $|\alpha|<41^\circ$.

Orient the outsider direction $u$ so its normal with the pivot is $n$. Write the unit foot as $\sigma\cos\psi\,n+\sin\psi\,(n\times u)$ with $|\psi|<90^\circ$. Its allowed bearing and phase satisfy
$$
\cos\psi+\cos(H+|\alpha|)\ge d,\qquad H=h\quad(\sigma=-1),\quad H=180^\circ-h\quad(\sigma=+1).
$$
The domain shrinks as $H$ grows since $76^\circ\le H\le104^\circ$ and $|\alpha|<41^\circ$.

For two outsiders of the same sign, meridional transport rotates their normal frames by at most $|\alpha_i-\alpha_j|$. The direct clearance is at most the chord between their feet after this transport, including parallel outsiders. The two placements therefore require $|\alpha_i-\alpha_j|+|\psi_i-\psi_j|>44.98^\circ$.

The checker subdivides $|\alpha|$ into closed $1/16$-degree bins and bounds $|\psi|$ on each bin with outward-rounded cosines. The resulting outer corners bound 15 weighted sums of $|\alpha|$ and $|\psi|$. In coordinates $x=\alpha+\psi$, $y=\alpha-\psi$, the separation condition is $\max(|x_i-x_j|,|y_i-y_j|)>44.98^\circ$. The checker orders points by $x$ and excludes each possible set with exact rational linear inequalities.

| Number excluded from one sign | Effective width $H$ at least |
|---:|---:|
| 2 | 99.375° |
| 3 | 93.4375° |
| 4 | 89.75° |
| 5 | 82.625° |
| 6 | 81.125° |
| 7 | 78.625° |

For $82.625^\circ\le h\le86.5625^\circ$, at most four outsiders have negative sign and at most two have positive sign. For $h\ge89.75^\circ$, at most three have each sign. Seven outsiders cannot all lie outside the projected pair in either interval.

Run `python3 check_homogeneous.py` with Python assertions enabled and libz3 available.
