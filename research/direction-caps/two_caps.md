# Excluding clusters about two directions

Let nine tangent axes have pairwise clearance at least $a=0.7653$. All angles between directions are projective. No two caps of slope $1/52$ can contain all nine directions. If one cap is centered at a repeated direction and the other at an actual direction, slope $1/42$ suffices. If the centers are both repeated directions, slope $1/36$ suffices. In particular, in the two-doublet row **some singleton direction is more than $\arctan(1/36)$ from both doublet directions**, whatever the angle between those doublets.

There is a stronger conclusion when two selected feet have chord at most one. Their axis directions have separation less than $40.8^\circ$. If $k=2,3,4$ axes are known to lie on these two directions counting multiplicity, there must be another axis farther than $7^\circ,8^\circ,9^\circ$ respectively from **both**. The $9^\circ$ conclusion applies to a short edge between the two repeated directions in the two-doublet row. [Sharp pair-angle formula](anchor.md)

For this anchored assertion take $N$ to be the midpoint of the projective geodesic between the two directions. These $k$ axes are within $20.4^\circ$ of $N$. If every other direction were within $t$ degrees of either, all nine would be in the concentric outer cap of angle $20.4^\circ+t$. Their sections at height zero have radii at most $\sec(20.4^\circ)$ and $\sec(20.4^\circ+t)$ respectively. Counting runs of the two types in the nine cyclic angular gaps gives the following exact strict contradictions by the [annulus argument](README.md).

| $k$ | $t$ | Lower bound on sum of nine gaps |
| --- | ---: | ---: |
| 2 | 7° | 361.3° |
| 3 | 8° | 360.6° |
| 4 | 9° | 360.5° |

## Two caps at arbitrary separation

Suppose instead that all axes are within the two caps of slope $s$. Assign each to a center, designating the claimed exact-center axes in their own clusters. Set $\alpha=\arctan s$, $\rho_0=\arctan(1/2)$, and let $\beta$ be the projective angle of the centers. If $\beta/2+\alpha\le\rho_0$, the nine-axis cap bound already gives a contradiction. Otherwise $\beta>2\rho_0-2\alpha$. All cross-cluster pairs have distinct directions. Let $n$ be the common normal of the two centers.

Rigidly rotate the second cluster about $n$ to align its center with the first. Choose this common center as the new vertical. Within each cluster all line distances are preserved. For a cross-cluster pair of original directions $u_i,u_j$, let $n'$ be its unit common normal oriented to make an acute (or zero) angle with $n$. The sine of this angle is the norm of the projection of $n$ onto their span. If both directions are exact centers it is zero. With just one exact center it is at most $\sin\alpha/\sin(\beta-\alpha)$ by the two-dimensional projection formula. With both perturbed it is at most $\sin\alpha/\sin(\beta/2-\alpha)$: the $2\times2$ Gram matrix of $u_i,u_j$ has smallest eigenvalue at least $1-\cos(\beta-2\alpha)$, and each of $|n\cdot u_i|,|n\cdot u_j|$ is at most $\sin\alpha$.

Let $\chi$ be one of these sine upper bounds. Since $|(p_i-p_j)\cdot n'|\ge a$ and $\|p_i-p_j\|\le2$, the absolute difference of the two foot projections on $n$ is at least
$$
 a\sqrt{1-\chi^2}-\sqrt{4-a^2}\,\chi .
$$
Rotating about $n$ preserves the two foot projections. Moving each foot to its intersection with the horizontal plane changes its $n$-projection by at most $s^2$ for a perturbed direction and by zero for an exact center: the line parameter has size at most $s$ and its $n$-component is at most $\sin\alpha$. This bounds the separation of the horizontal sections of every cross pair. The within-cluster sections retain distance at least $a$.

For exact computation use $\alpha\le s$, $\sin(2\rho_0)=4/5$, $\sin\rho_0>0.4472$, $\sqrt{4-a^2}<1.85$ and $\sqrt{1-\chi^2}\ge1-\chi^2$. Thus $\chi$ can be replaced by $s/(4/5-3s)$ with one perturbed direction and $s/(0.4472-2s)$ with two. Each section radius belongs to $[1,1+s^2/2]$, with radius exactly one at an exact center. Using these intervals and the corresponding lower bound for pair separation, the planar cosine law bounds each angular gap from below. Its worst cosine on a radius rectangle occurs at a corner. There are four types of sections, according to cluster and exact-center status. A four-count recursion tries every cyclic ordering and every assignment of the nondesignated axes to the two clusters. The least total angular gap still exceeds $360^\circ$.

| Axes fixed at centers | $s$ | Lower bound on sum of nine gaps |
| --- | ---: | ---: |
| None required | $1/52$ | 360.55° |
| Two at the first, one at the second | $1/42$ | 361.35° |
| Two at each | $1/36$ | 360.85° |

Run `python3 two_caps.py` to verify both tables with exact arithmetic. These cases restrict the full two-doublet and one-doublet families. Neither cap hypothesis follows from a chirality label alone.
