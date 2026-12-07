# Direction-angle ratios for two straddled outsiders

Let a parallel pair $A$ straddle tangent axes $B$ and $C$ of distinct directions. Orient their common normal $n_{BC}$ so that $X=p_B\cdot n_{BC}$ and $Y=p_C\cdot n_{BC}$ satisfy $X-Y\ge d_0=0.7653$. For $Y\ge0$, the acute angles $B_0$ and $C_0$ between incoming and outgoing common-normal lines at the two outsiders satisfy
$$
 C_0 < 0.4845 B_0,\qquad C_0<28^\circ,\qquad B_0>36^\circ .
$$
For $X\le0$, the conclusion exchanges $B$ and $C$. The acute direction angle between $A$ and the outsider with the larger absolute projection is less than $0.4845$ times its counterpart and is below $29^\circ$.

Write $q=1-d_0$ and $a=\arcsin q$. Each straddled foot has absolute projection at most $q$ on its common normal with $A$. Its tangent-foot radius in its transverse plane therefore makes an angle at most $a$ with the line perpendicular to the incoming normal. The projective-circle triangle inequality gives
$$
 B_0\ge\arcsin |X|-a,\qquad C_0\le\arcsin |Y|+a.
$$
When $Y\ge0$, put $x=Y$. Then $0\le x\le q$ and $X\ge d_0+x$. Consequently
$$
 \frac{\sin C_0}{\sin B_0}
 \le \frac{\sin(a+\arcsin x)}{\sin(\arcsin(d_0+x)-a)}<0.4845.
$$
The final numerical inequality is the [checked nested-pair bound](../two-pair-refinement/nested_pivots.md). Concavity of sine on $[0,90^\circ]$ gives the ratio of acute angles. The spherical sine rule gives the corresponding direction-angle ratio. The endpoint estimates use $a<13.6^\circ$ and $\arcsin d_0>49.6^\circ$. Reversing the outgoing normal exchanges the two cases.

The [constraint generator](outsider_ratios.py) reads the signs and the two heights on the outgoing normal directly from the frame. The optional `one_straddled=True` also tests a single straddled outsider when the other incoming absolute angular height is at most $13^\circ$. The same proof applies since $\sin 13^\circ<q$.
