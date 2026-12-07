# Foot caps on the two sides of a parallel pair

Let a parallel pair have unit feet at $(m,h)$ and $(m,-h)$ in its transverse disk, with $m^2+h^2=1$, $m\ge0$. Write $e$ for the first coordinate direction. If $m=0$, either choice of perpendicular to the chord can serve as $e$. Put $d=7653/10000$.

Suppose $2m<d$. Let $p$ be another tangent foot whose signed projection on the common normal lies outside both pivot projections with clearance at least $d$. This includes either foot of a different pair straddling the pivot. The transverse projection $(x,y)$ of $p$ belongs to the unit disk. The common normal $n$, oriented toward $p$, separates $(x,y)$ by at least $d$ from the whole pivot segment.

If $y>h$, the point $(x,y)$ lies within distance $2m$ of $(m,h)$. Indeed the portion of the unit disk above $y=h$ is the convex hull of the corresponding upper circular arc, each point of which is within chord distance $2m$ of that endpoint. The same argument applies below $y=-h$. Therefore $|y|\le h$. The closest point of the pivot segment to $(x,y)$ is $(m,y)$. We obtain the two alternatives

$$
p\cdot e=x\ge m+d
\qquad\text{or}\qquad
p\cdot(-e)=-x\ge d-m.
$$

For $m>0$, the signed normal selects the alternative. Indeed $d\le n_x(x-m)+n_y y-h|n_y|\le n_x(x-m)$. The sign of $n_x$ is the sign of the sum of the two pivot projections on $n$, since the pivot midpoint is $(m,0)$. In the angular formula these two projections are the sines of their signed angular heights, each in $[-90^\circ,90^\circ]$. The sum of their sines has the same sign as the sum of their angular heights. If both heights are opposite endpoints, both sums vanish.

For pivot width $w$ the midpoint coordinate is $m=\cos(w/2)$. The [checker](pivot_foot_caps.py) verifies these consequences with rational sine enclosures.

| Width | Front cap of height $d+m$ | Back cap of height $d-m$ |
| --- | --- | --- |
| $136^\circ\le w<180^\circ$ | At most two feet | |
| $136^\circ\le w\le161^\circ$ | At most one foot | |
| $136^\circ\le w\le152^\circ$ | Empty | |
| $165^\circ\le w<180^\circ$ | | At most three feet |
| $179.4^\circ\le w<180^\circ$ | | At most two feet |
| $w=180^\circ$ | At most two feet | At most two feet |

The first threshold gives $2m<d$. A cap of height $H$ has chord diameter $2\sqrt{1-H^2}$ when $0\le H\le1$. The one-foot threshold makes this diameter less than $d$ and the zero-foot threshold makes its height greater than one. A cap of height at least $19/25$ contains [at most two feet](../foot-triples/cap.md), and one of height at least $12663/20105$ contains [at most three](../foot-triples/four_cap.md). These two theorems apply to every retained subset at the stated clearance. For $m=0$ both caps have height $d$, so at most four eligible feet are possible in total.
