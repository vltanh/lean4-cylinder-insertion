# A parallel pair straddles at most five other axes

Let two parallel tangent axes have distinct unit feet. Say that they straddle an outsider if its foot projects strictly between theirs on the unit common normal. If all the line distances are at least $d_0=7653/10000$, at most five outsiders can be straddled. The meridional argument below bounds each branch by three. The [six-outsider exclusion](six_outsiders.md) rules out filling both branches to capacity. The proof allows two outsiders to be parallel to each other and covers equality at the larger octagonal clearance.

Three on one branch are attainable. The [five rational tangent frames](three-outsiders.json) give a parallel pair and three same-branch outsiders with all ten distances above $0.799$. The [example checker](check_example.py) verifies the distances and branch signs exactly.

## Coordinates at the parallel pair

Take the pivot direction to be $z$. The two pivot feet are $p_\pm=\pm\sin h\,v+\cos h\,b$, where $v,b$ are perpendicular horizontal unit vectors and $0<h\le90^\circ$. For an antipodal pair choose either perpendicular $b$. Orient each straddled outsider's direction $u$ so that $n=(z\times u)/\|z\times u\|$ points toward $v$. Write $n=\cos\alpha\,v+\sin\alpha\,b$. Clearance on the two sides requires
\[
d_0-\sin(h-\alpha)\le p\cdot n\le\sin(h+\alpha)-d_0.
\]
Consequently $\sin h\cos\alpha\ge d_0$, $|\alpha|<41^\circ$ and $|p\cdot n|\le 1-d_0$. Put $\phi=\arcsin(p\cdot n)$, so $|\phi|<14^\circ$. The branch is the opposite of the sign of $p\cdot z$, since $n\times u$ is the negative normalized projection of $z$ onto the transverse plane. There are two choices $s=\pm1$ for this component,
\[
p=\sin\phi\,n+s\cos\phi\,(n\times u).
\]

## Two outsiders on the same branch

For distinct outsider directions $u_i,u_j$, parallel transport $T$ along their shorter great-circle arc from $u_j$ to $u_i$. Antipodal directions would give opposite horizontal normals, whereas both normals point toward $v$. For any $x\perp u_j$ the transporting rotation gives
\[
Tx=x-\frac{x\cdot u_i}{1+u_i\cdot u_j}(u_i+u_j).
\]
The factors $n_i\cdot u_j$ and $n_j\cdot u_i$ have opposite signs or are both zero, since their numerators are opposite scalar triple products. Thus $n_i\cdot Tn_j\ge n_i\cdot n_j$ and $\angle(n_i,Tn_j)\le |\alpha_i-\alpha_j|$. Transport preserves oriented angles in the tangent planes. For equal branch signs $s$, the triangle inequality bounds $\angle(p_i,Tp_j)$ by $|\alpha_i-\alpha_j|+|\phi_i-\phi_j|$.

The rotation fixes the common normal of the two outsider lines. Their distance is at most $\|p_i-Tp_j\|$. For equal directions take $T$ to be the identity and the distance is exactly this chord. In either case, equal branch signs require
\[
|\alpha_i-\alpha_j|+|\phi_i-\phi_j|\ge 2\arcsin(d_0/2)>44.98^\circ.
\]

## Three per branch

Order four proposed outsiders of the same branch by increasing $\alpha$. Each successive pair must increase at least one of $x=\alpha+\phi$ and $y=\alpha-\phi$ by more than $44.98^\circ$. The [integer checker](check_capacity.py) exhausts the closed bins of width $1/8$ degree for the common $h$ and each $\alpha$. Within a bin it bounds $\sin(h\pm\alpha)$ above and inverts the two projection inequalities with outward rounding to bound $\phi$. Its sine bounds use rational Taylor polynomials. Two points in one bearing bin have angular separation sum below $1/8+28$ degrees.

For each width bin the checker scans the bearing bins in increasing order. For each path length through three it keeps separate lower bounds on the smallest possible final $x$ and $y$. For an extension in the next bin, its upper bearing endpoint supplies a necessary lower bound on $\phi$ for an $x$ increase or an upper bound on $\phi$ for a $y$ increase. The lower bearing endpoint and the resulting phase interval bound both new minima from below. These separate minima can only enlarge the possible paths. Among 167,194 nonempty width and bearing strips, no four-point path survives. Each branch holds at most three outsiders. The first half-width bins that permit paths of length two and three start at $414/8$ and $506/8$ degrees. Two outsiders on one branch therefore require pivot width at least $103.5^\circ$, and three require at least $126.5^\circ$. A pivot straddling at least three or at least five outsiders, respectively, satisfies the same width bounds by the pigeonhole principle.

The [angular constraints](transport.py) apply the two-foot inequality and the branch count directly to a grouped determinant order. Crossing signs orient each common normal toward the difference of the pivot feet. The oriented side of that normal occupied by the outsider foot determines its branch. The [bearing-span bounds](span.md) also constrain the separation of any two or three same-branch bearings at the pivot.

Any three same-branch outsiders include one with direction less than $46^\circ$ from the pivot. For two outsiders the bound is $77^\circ$. [Direction inclinations](inclination.md) · [Opposite hemispheres and consecutive turns](signed_turn_bounds.md)

If the pivot width belongs to $[165.25^\circ,173.125^\circ]$ or $[179.5^\circ,180^\circ]$, at least one of the other seven axes must be straddled. [Outside-foot proof](homogeneous.md)

Run from the repository root with Python assertions enabled.

```sh
python3 research/straddled-outsiders/check_capacity.py
python3 research/straddled-outsiders/check_six.py --workers 2
python3 research/straddled-outsiders/check_example.py
python3 research/straddled-outsiders/check_inclination.py
python3 research/straddled-outsiders/check_signed_turns.py
python3 research/straddled-outsiders/check_blocks.py
python3 research/straddled-outsiders/check_homogeneous.py
```
