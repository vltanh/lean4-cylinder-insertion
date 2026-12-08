# Direction caps and short-chord components

For nine lines tangent to the unit sphere with mutual clearance at least $a=7653/10000$, every projective direction cap satisfies the following occupancy bounds. The cap of slope $s$ about $N$ consists of directions making an unoriented angle at most $\arctan s$ with $N$. Parallel axes count separately.

| Slope | Maximum axes in any cap |
| --- | ---: |
| $1/40$ | 5 |
| $1/8$ | 6 |
| $2/7$ | 7 |
| $1/2$ | 8 |

At the eight-ring clearance $d=\sqrt{2-\sqrt2}$, join tangency feet whose chord is at most $r$. Each resulting graph is a disjoint union of paths, with the following component bounds.

| $r$ | Largest allowed component | A spanning supergraph after relabeling |
| --- | ---: | --- |
| 0.76541 | 5 vertices | $P_5+P_4$ or $3P_3$ |
| 0.7662 | 6 vertices | $P_6+P_3$ or $P_5+P_4$ |
| 0.7686 | 7 vertices | $P_7+P_2$, $P_6+P_3$ or $P_5+P_4$ |

Here $P_j$ is the path on $j$ vertices. In particular **at least 29 of the 36 chords strictly exceed 0.7686**. The second and third rows already hold at clearance $a$. The first uses $0.76536<d$. These restrictions hold for every feasible arrangement, with no contact representative or generic-position assumptions.

## Bounding cap occupancy

Choose the vertical axis $N$. A line of slope at most $s$ intersects the plane $z=0$ at a point $\rho(\cos\theta,\sin\theta)$, with $1\le\rho\le\sqrt{1+s^2}$. Indeed, along a line $p+t u$ through its unit foot the squared radius is $1+t^2$, while at height zero $|t|=|p_z/u_z|\le s$. Section points on two distinct lines must have separation at least $a$.

Suppose $k$ directions lie inside a small cap, for $k=6,7,8$. If every remaining direction also lay within an outer cap $\cos b\ge c$, all nine sections would be in two concentric annuli of outer radii $r_0$ and $1/c$. From the planar cosine law, for two section radii $x,y$ the upper cosine bound for their angle is $(x^2+y^2-a^2)/(2xy)$. On a rectangle the maximum occurs at a corner since in either coordinate an interior turning point can only be a minimum. The checker verifies the following strict angular gap lower bounds (in degrees). The small radii use rational upper bounds.

| $k$ | $r_0$ | $c$ | small/small | mixed | outer/outer |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 | 1.0004 | 4/5 | 44.9 | 37.7 | 35.6 |
| 7 | 1.008 | 3/4 | 44.5 | 34.5 | 33 |
| 8 | 1.0401 | 7/10 | 43 | 30.5 | 30.5 |

In cyclic order let $j$ count runs of the $k$ marked small directions. The three gap counts are $k-j,2j,9-k-j$. For every possible $j$ their lower bounds sum to more than $360^\circ$. Thus some further line has inclination $b$ with $0\le\cos b<c$. For nine lines in the slope-$1/2$ cap, the same annulus argument gives nine gaps strictly larger than $40^\circ$ immediately.

Rotate horizontally so that the further line has direction $(\sin b,0,\cos b)$ and foot $(\cos b\cos t,\sin t,-\sin b\cos t)$. It suffices to take $0\le t\le\pi/2$. Reflection in $y=0$ negates $\sin t$. A half-turn about the $y$-axis followed by reversing the direction negates $\cos t$ while restoring the displayed direction and preserving the projective cap.

Write a small-cap direction as $(v_x,v_y,1)$, with $v_x^2+v_y^2\le s^2$. Put
$$
 h=\frac{v_y}{\sin b-v_x\cos b},\qquad
 |h|\le H=\frac{s}{\sqrt{1-(1+s^2)\cos^2 b}} .
$$
Here the denominator in $h$ is positive because the outer inclination exceeds the inner cap angle. The bound follows by squaring and maximizing over the slope disk, or by maximizing $\sqrt{s^2-v_x^2}/(\sin b-v_x\cos b)$. The two directions are distinct. Taking their cross product gives the exact skew distance
$$
 \frac{\big|\rho\sin\theta-\sin t+
             h(\rho\cos b\cos\theta-\cos t)\big|}
      {\sqrt{1+h^2}} .
$$

The checker covers the whole range of $t$, $\cos b$, and $\theta$ by closed bins. It takes integer upper bounds $x$ for $|\rho\sin\theta-\sin t|$ and $y$ for $|\rho\cos b\cos\theta-\cos t|$, allowing the entire section annulus. It maximizes $(x+h y)/\sqrt{1+h^2}$ over a rational enlargement of $0\le h\le H$. For each outer box it keeps every angular bin for which the distance upper bound reaches $a$. It then tries each retained bin as the first in a cyclic sequence and repeatedly chooses the earliest possible next bin with the required separation, including the closing gap. Greedy placement minimizes the last unwrapped position for that first bin. Failure for every first bin proves that $k$ separated sections cannot fit. Grid endpoints, equalities, horizontal outside lines and vertical inner lines are included.

## From a short foot chord to a direction cap

Write $p,q$ for two feet, $l=\|p-q\|\le r$, and $u,v$ for their unit directions. For nonparallel lines, orient their common unit normal $n$ so $(q-p)\cdot n\ge a$. Then $n$ is within sine $\epsilon=\sqrt{1-a^2/r^2}$ of the oriented chord. The directions $u,v$ are parallel to $p\times n,q\times n$, respectively. Put $A=(p+q)\cdot n/2$ and $B=(q-p)\cdot n/2$. We have $|A|\le\epsilon$, since $p+q$ is perpendicular to the chord, and $|B|\le r/2$. Consequently
$$
 \|p\times n\|^2\|q\times n\|^2
  =(1-A^2-B^2)^2-4A^2B^2
  \ge (1-\epsilon^2-r^2/4)^2-\epsilon^2r^2=:D>0 .
$$
The sine of the projective angle between $u,v$ is at most
$$
 \frac{|n\cdot(p\times q)|}{\sqrt D}
 \le\frac{r\sqrt{1-r^2/4}\,\epsilon}{\sqrt D}.
$$
Indeed $p\times q$ is orthogonal to the chord, and $l\sqrt{1-l^2/4}$ increases on this range. Parallel directions satisfy the same upper bound immediately.

Along a simple path on $k$ vertices, take the midpoint by length of its direction path in the projective sphere. All $k$ directions are within half the total length of that midpoint. Applying the last sine bound to each of the $k-1$ edges gives a forbidden cap. The exact comparisons for $(r,k)=(0.76541,6),(0.7662,7),(0.7686,8)$ are checked below.

## Why only path components remain

It suffices to consider $r=0.7686$. On an oriented short edge write $q=c p+b w$ with $w$ its outgoing unit bearing, $c=1-l^2/2$ and $b=l\sqrt{1-l^2/4}>0.70$. The distance from $q$ to the line at $p$ gives $|u\cdot w|\le \sqrt{r^2-a^2}/b<0.11$. The two allowed cones of outgoing bearings are centered at opposite perpendiculars to $u$. Bearings in one cone differ by at most 0.22 in norm. For two short neighbors the $c$ values differ by at most $e=(r^2-a^2)/2$ and their $b$ values differ by at most $e/0.70$. The feet of two neighbors in the same cone would be separated by at most $e+e/0.70+0.22<a$. Thus the maximum degree is two.

The cap bound excludes cycles of order at least eight, since such a cycle contains a simple path on eight vertices. For a putative cycle of order $3\le k\le7$, consistently orient the minor great-circle edges and let $n_i$ be their unit poles. At any shared vertex the incoming *forward* and outgoing forward bearings are in the same cone. Consequently $\|n_i-n_{i+1}\|\le0.22$. If $m$ is the average of the poles, $\|n_i-m\|\le0.22\cdot12/7$, by averaging cyclic graph distances. In particular $m\ne0$. For $N=m/\|m\|$ we have $N\cdot n_i>0.92$. On each arc $\gamma$ parametrized by arclength, the azimuth derivative about $N$ is $(N\cdot n_i)/(1-(N\cdot\gamma)^2)$ and lies in $(0,1/0.92)$. The denominator is at least $(N\cdot n_i)^2$ since $\gamma\perp n_i$. Every edge has arclength less than $4/5$. The total azimuth change is positive and less than $7(4/5)/0.92<2\pi$, contradicting closedness. This proves the path property at all three cutoffs. To obtain the listed spanning graphs, repeatedly concatenate two components when their sizes sum to at most the row's maximum.

## Replay

Run `python3 check.py` with Python 3.9 or later. The three cone exclusions cover 11,552, 5,430 and 5,068 outer boxes respectively. The trigonometric enclosures use rational Taylor bounds and Machin's identity. All decisions use integer or rational arithmetic. These restrictions eliminate continuous regions within the contact families. Global exclusion of the remaining placements is still open.

At exact octagonal clearance, at most four directions lie in a cap of slope $1/250000$. At most three fit in a cap of slope $1/2000000000$ by the [four-axis extension](four_cap.md). The [snapping proof](five_cap.md) uses the original five-parallel graph checker. At most two fit in a cap of slope $10^{-16}$ by the [triple cap proof](three_cap.md). An [independent algebraic bound](three_cap_algebraic.md) also gives a uniform triple gap.

The [near-contact chord bounds](near_contact_chords.md) force 30 squared chords above $d^2+10^{-14}$ and make the chords of squared length at most $d^2+10^{-36}$ a matching.
