# Direction ordering at two nested parallel pairs

Let parallel pair $A$ straddle parallel pair $B$ and an outsider $C$, with all five tangent lines at clearance at least $d=7653/10000$. Write $D_{ij}\in[0,90^\circ]$ for the unoriented angle between their directions. Then
$$
\begin{aligned}
 B\text{ straddles }C &\implies D_{AB}<0.4845 D_{AC},\\
 C\text{ lies outside the projections of }B &\implies D_{AC}<0.4845 D_{AB}.
\end{aligned}
$$
The smaller direction angle is below $29^\circ$ in both cases. If both kinds of outsiders occur at one pair $A$, the closer kind has sine of its tilt below $0.4845^2$ times the sine for the farther kind. The three directions cannot be coplanar. In that case all three common-normal lines would coincide, and every $B$ foot and the $C$ foot would project within $1-d$ of zero on that line. Their clearance would be at most $2(1-d)<d$.

Set $q=1-d$, $a=\arcsin q$, and let $n_{ij}$ be a unit common normal of directions $i,j$. The straddling by $A$ puts both $B$ feet in $|p\cdot n_{AB}|\le q$ and the $C$ foot in $|p_C\cdot n_{AC}|\le q$. On the transverse foot circle of $B$, the two allowed arcs have angular radius $a$ about the two directions perpendicular to $n_{AB}$. The two $B$ feet occupy opposite arcs, because the greatest chord of one arc is $2q<d$.

Write $B_0,C_0$ for the acute angles between the two incident common-normal lines at groups $B,C$. In both cases let $y=|p_C\cdot n_{BC}|$.

* If $B$ straddles $C$, then $y\le q$. At $C$, the two normal lines are within $a$ and $\arcsin y$ of the line perpendicular to the foot, so $C_0\le a+\arcsin y$. At least one $B$ foot has absolute projection at least $d+y$ on $n_{BC}$. Its projection on $n_{AB}$ has magnitude at most $q$. The associated projection angles therefore give $B_0\ge\arcsin(d+y)-a$.
* Suppose the $C$ foot is outside the projections of both $B$ feet. Orient $n_{BC}$ so its projection exceeds both by at least $d$. The mean of the $B$ feet has norm at most $q$ from their opposite arcs, so the $C$ projection is positive and $y\ge d-q$. Of the two arc centers at $B$, choose the one with nonnegative projection on $n_{BC}$. Its projection is $\sin B_0$. Its occupied foot projects by at least $\sin(B_0-a)$, so $B_0\le a+\arcsin(y-d)$. At $C$, the two projection angles give $C_0\ge\arcsin y-a$.

The first case bounds $\sin C_0/\sin B_0$ and the second bounds $\sin B_0/\sin C_0$ by the same expression
$$
R(x)=\frac{\sin(a+\arcsin x)}{\sin(\arcsin(d+x)-a)},\qquad -q\le x\le q,
$$
using $x=y$ or $x=y-d$. Its denominator is positive since $d>2q$. For $k=0.4845$, put $u=\sqrt{1-q^2}$ and $S(t)=\sqrt{1-t^2}$. The desired inequality $R(x)<k$ is
$$
u\big((1-k)x-kd\big)+q\big(S(x)+kS(d+x)\big)<0.
$$
Use the tangent bound $S(y)\le(1-ty)/S(t)$ at $t=409/2000$ for the first semicircle, and at $t=d+409/2000$ for the second. The [checker](nested_pivots.py) rounds the three square roots down to multiples of $10^{-8}$ by integer square roots. The resulting expression is an affine upper bound, strictly negative at both endpoints $x=\pm q$.

The spherical sine rule gives $\sin D_{AB}/\sin D_{AC}=\sin C_0/\sin B_0$. For $0\le t\le90^\circ$, $\arcsin(k\sin t)\le kt$ by concavity of sine, and $\arcsin k<29^\circ$. The same inequalities bound the acute vertex angles and the corresponding scaled negative log-sines. Run `python3 research/two-pair-refinement/nested_pivots.py` from the repository root.
