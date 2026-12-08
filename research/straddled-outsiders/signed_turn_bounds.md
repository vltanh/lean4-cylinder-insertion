# Signed turns at one parallel pair

Let a parallel tangent pair of pivot direction $z$ straddle three other axes. Use the orientations, bearings $\alpha_i$, phases $\phi_i$, and branches $s_i$ from the meridional capacity proof. Order the outsiders by increasing bearing. Write $\beta_i=\angle(z,u_i)$ for the **oriented** polar angle and $b_i=\min(\beta_i,180^\circ-\beta_i)$ for the inclination. All clearances are at least $7653/10000$.

* Two outsiders on the same branch and in opposite outward pivot hemispheres have $\min b_i<65^\circ$.
* Three outsiders on the same branch and in alternating outward pivot hemispheres have $\min b_i<20^\circ$.
* For three on the same branch, let the signed meridional frame turns for the two consecutive pairs have the same sign. Then $\min b_i<24^\circ$, and the pivot width belongs to $[127.5^\circ,162.25^\circ]$. If all inclinations are at least $20^\circ$, the width belongs to $[133.625^\circ,152.375^\circ]$.

For a consecutive pair put $r_i=\tan(\beta_i/2)$, $\delta=\alpha_j-\alpha_i$, and $q=|1-r_i r_j|/(1+r_i r_j)$. Napier's analogies for the triangle of the pivot and the two outward-oriented outsider directions give
$$
|\theta_{ij}|=2\arctan\bigl(q\tan(\delta/2)\bigr).
$$
The turn sign changes when $\beta_i+\beta_j$ crosses $180^\circ$. The sign of the ordered triangle determinant is constant along the increasing bearing order, since the whole span is below $82^\circ$. Thus the signs of the two turns agree precisely when the polar-angle sums for the two consecutive pairs are on the same side of $180^\circ$. A zero turn cannot occur for a feasible same-branch pair because $|\phi_j-\phi_i|<28^\circ$.

If both inclinations are at least $b$, then $t\le r_i,r_j\le1/t$ for $t=\tan(b/2)$. This bounds $q$ by $\cos b$. If the two outsiders lie on opposite sides of the pivot equator, one radius is at least one and the other at most one, so $t\le r_i r_j\le1/t$. This sharpens the bound to $(1-t)/(1+t)=\cos b/(1+\sin b)$. For $0\le q\le1$, $x\mapsto\arctan(q\tan x)$ is convex on $[0,41^\circ]$ and vanishes at zero. The secant through its endpoints gives $|\theta_{ij}|\le\lambda\delta$ as soon as $\tan(41^\circ\lambda)\ge q\tan41^\circ$. Rational sine enclosures verify the slopes used below.

For each same-branch consecutive pair,
$$
|\theta_{ij}+s(\phi_j-\phi_i)|>44.98^\circ.
$$
The phase difference is below $28^\circ$, so the sign of the left-hand expression before taking its absolute value is the sign of $\theta_{ij}$. When the two turn signs agree, one may add their signed inequalities. The intermediate phase cancels, yielding
$$
\lambda(\alpha_3-\alpha_1)+|\phi_3-\phi_1|>89.96^\circ .
$$
For a fixed width bin, the checker encloses every endpoint in closed bearing and phase strips on a grid of $1/16$ degree. It subtracts a lower endpoint for $\lambda\alpha\pm\phi$ from its largest upper endpoint across the strips. The table in the checker gives the resulting necessary pivot width ranges, including both bin boundaries. For the opposite-hemisphere bounds it uses the consecutive-pair inequality with the improved $\lambda$ in the original closed $1/8$ degree path checker, taking two steps for alternating hemispheres.

Run `python3 check_signed_turns.py` with assertions enabled.
