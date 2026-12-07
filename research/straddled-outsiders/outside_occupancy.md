# Exterior sign counts at a parallel pair

The [exterior graph bounds](outside.md) apply to a subset of the axes in any packing. At a pivot of width $w=2h\ge152^\circ$ with midpoint direction $b$, orient each exterior normal $n$ toward $b$. A positive outsider has its foot above both pivot feet on $n$, and a negative outsider has its foot below both. The following counts include both feet of an exterior parallel pair.

| Pivot width | Maximum positive outsiders | Maximum negative outsiders |
| --- | ---: | ---: |
| $152^\circ\le w\le161.25^\circ$ | 1 | 5 |
| $161.25^\circ\le w\le173.125^\circ$ | 2 | 4 |
| $173.125^\circ\le w\le180^\circ$ | 3 | 3 |

At a shared endpoint both rows apply. Each doublet straddling this pivot supplies one positive and one negative outsider. The incoming straddle also forces $w>152^\circ$. Thus two incoming doublets require $w>161.25^\circ$, and three require $w>173.125^\circ$.

For the bearing $\alpha=\angle(n,b)$, either exterior sign requires $\cos(H+|\alpha|)\ge d-1$, with $H=180^\circ-h$ for the positive sign and $H=h$ for the negative sign. The rational sine enclosure gives $\sin(13.6^\circ)>1-d$, hence $H+|\alpha|<103.6^\circ$. A positive outsider has $|\alpha|<h-76.4^\circ$, and a negative outsider has $|\alpha|<103.6^\circ-h$. Consequently, the projective separation of two exterior normals is below $207.2^\circ-w$. If either is positive it is below $27.2^\circ$, and if both are positive it is below $w-152.8^\circ$.

For $w<180^\circ$ the raw common normal points toward $b$ exactly when the sum of the two raw pivot projections is positive. This sign equals the sign of the sum of their inverse-sine heights because inverse sine is odd and strictly increasing. Exterior normals have $|\alpha|<40^\circ$, so the sum cannot vanish. At $w=180^\circ$ the [angular constraints](outside_occupancy.py) omit sign-dependent guards and retain the projective bound and the seven-outsider exclusion. The direct incoming bounds also hold there.
