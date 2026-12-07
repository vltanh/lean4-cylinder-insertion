# Equatorial caps for the first doublet in label 487

In the six-direction shape **012333-000002003232110**, the first five edge tags are zero. Orient each shared normal according to its stored ray. Both feet of group 0 project at least $d=\sqrt{2-\sqrt 2}$ above each outsider. For an outside foot $p$ in direction group $j$, let $y_p$ denote its scalar projection on that normal, and $C_j$ the normal's angle around group 0. The allowed angles on this signed side form the circular cap

$$
A_p=[C_j-B_p,C_j+B_p],\qquad \cos B_p=y_p+d.
$$

Every cap contains both original feet, and $B_p<104^\circ$ since $y_p+d\ge d-1>\cos104^\circ$.

Let $W\le180^\circ$ denote the minor separation of the first doublet. Group 2 has width at least $152^\circ$ and is segregated from group 0. On their common normal, the smaller of group 0's two projections is at most $\cos(W/2)$, and the larger of group 2's two projections is at least $-\cos76^\circ$. Consequently $d\le\cos(W/2)+\cos76^\circ$, which gives $W<120^\circ$. Clearance within group 0 gives $W\ge45^\circ$. Each cap complement is a connected open arc of length greater than $152^\circ$ avoiding the two feet. If it met their minor arc, it would fit inside that arc. Thus the whole minor arc lies in each $A_p$.

Lift the caps to their real intervals containing the minor arc and put $L_p=C_j-B_p$, $R_p=C_j+B_p$. Their intersection has length at least $45^\circ$. Replace the first doublet by feet at $a=\max_p L_p$ and $a+45^\circ$. These axes meet the original signed clearances to the outsiders and achieve the allowed equality within the doublet. The two end labels are interchangeable in this shape, so they may be assigned in this oriented order. The direction determinants and signed cross-group tags are preserved.

Delete any one of the seven outside axes, say $r$. The common interval of the six remaining caps has length strictly less than $90^\circ$. Otherwise it contains three feet $t,t+45^\circ,t+90^\circ$. Their three parallel axes clear one another and each of the six outsiders at $d$. This contradicts the checkpoint's exclusion of nine axes with a parallel triple. Consequently some $p,q\ne r$ satisfy $R_p-L_q<90^\circ$, allowing $p=q$.

For the generic direction-word reduction, apply the same arbitrarily small rigid rotations of the groups after the replacement. Direction determinants are independent of the change of feet. The normalized azimuth gap remains exactly $45^\circ$ modulo a full turn. Common normals vary continuously because the direction groups are distinct. Retain each original $B_p$ and take a continuous lift of its center near $C_j$. After reducing $a$ to one turn, the center equals its listed angular coordinate plus $-360^\circ$, $0$, or $360^\circ$. For any $\varepsilon>0$ the perturbation can be chosen to satisfy

$$
L_p<a+\varepsilon,\quad R_p>a+45^\circ-\varepsilon,\quad
\max_p L_p\ge a-\varepsilon,\quad
\min_{p\ne r}R_p-\max_{q\ne r}L_q<90^\circ+\varepsilon.
$$

For the perturbed angular height $h_p$, the scalar projection is $\sin h_p$. The unperturbed equality $\sin(90^\circ-B_p)-\sin h_p=d$ and $0.765<d<0.766$ allow the perturbed difference to stay in that open interval. The lower bound uses the repository's rational fine-weight envelopes. For the upper bound every certified threshold pair $(u,v)$ with $\sin u-\sin v>0.766$ gives the disjunction $90^\circ-B_p<u$ or $h_p>v$. Each threshold uses rational Taylor bounds.

| Direction word | $\varepsilon$ | Additional constraints |
|---:|---:|---|
| 130060 | $1^\circ$ | No-short-foot triangles, shared side comparisons, hemisphere cuts |
| 130062 | $0.001^\circ$ | The same cuts, finer cap thresholds, and spherical sine-law constraints |

Both checks use foot cutoff $51/200$ and longitude grid step 3. The random seeds are respectively 3 and 1. Both include the parallel-pair triples. The second word appends the spherical sine-law constraints after the hemisphere constraints.

Both word checks are included in the [catalogue replay](README.md).
