# Transporting the feet of two outsiders

Let three distinct oriented directions be $u,v,w$. For an outsider direction $v$ choose the bearing $n_v=(u\times v)/\|u\times v\|$. Its foot lies on the circle perpendicular to $v$ and has the form
$$
   p_v=\sin(f_v)n_v+s_v\cos(f_v)(n_v\times v),\qquad
   -90^\circ\le f_v\le90^\circ,\quad s_v\in\{-1,1\}.
$$
The angular coordinate about $v$ measured from $n_v$ is $t_v=-s_v(90^\circ-f_v)$. It agrees at the endpoints of the phase interval modulo a full turn for either branch. The same definitions apply to $w$ and do not require the pivot to straddle the outsiders.

Use the shorter rotation between $w$ and $v$, which fixes their common normal. The separation of the lines is the absolute difference of their projections onto that normal. It is bounded above by the chord distance between the two feet after this rotation. In the directed meridional coordinates this chord has length
$$
 2\left|\sin\big((\delta+t_w-t_v)/2\big)\right|,
$$
where $\delta=\operatorname{sgn}[u,v,w](180^\circ-B-C)$ and $B,C$ are the spherical triangle angles at $v,w$. This signed turn follows by parallel transport around the triangle, with the orientation conventions of the [signed turn derivation](../straddled-outsiders/signed_turn_bounds.md). The identity applies across opposite meridional branches as well. Generic group rotations preserve the strict clearance margin down to $7653/10000$ used by the angular certificate.

Since $2\sin(44.98^\circ/2)<7653/10000$, the angular expression must have distance greater than $44.98^\circ$ from every multiple of $360^\circ$. The generator applies this condition to $-360^\circ,0,360^\circ$ for every pair of distinct outsider directions at its selected pivots. Their signed phase, branch, normal rays, crossing signs and direction order are read from the same angular frame. Each necessary inequality is linear once the branch predicates are fixed.
