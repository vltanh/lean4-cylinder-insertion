# Eliminate the last bearing at a fixed foot

Eight retained sphere-tangent lines and a unit foot $q$ leave one projective circle of directions for a ninth line. At any positive squared clearance $D$, one canonical bearing and at most sixteen finite boundary bearings suffice to decide feasibility, with equality allowed. The [checker](fixed_foot_bearings.py) accepts rational input frames and either a rational clearance or the exact octagonal value $D=2-\sqrt2$.

Choose the first coordinate axis $e$ with $r=q\times e\ne0$, and put $s=q\times r$. These vectors are perpendicular with the same positive norm. Write $v=r+t s$ for a finite projective bearing and use $v=s$ for infinity. For each retained line $(p_i,u_i)$ set $n_i=(p_i-q)\times u_i$ and

$$ G_i(v,w)=(n_i\cdot v)(n_i\cdot w)-D\big(v\cdot w-(u_i\cdot v)(u_i\cdot w)\big). $$

First check the 28 original line gaps and all eight foot chords. A candidate bearing works iff every $G_i(v,v)\ge0$. For skew axes this follows by taking their common normal $u_i\times v$. For parallel directions the form vanishes and the foot chord is the exact line distance.

For finite $t$, each inequality is $A+2Bt+Ct^2\ge0$ with $(A,B,C)=(G_i(r,r),G_i(r,s),G_i(s,s))$. At infinity all its values have signs given by the $C$ coefficients. If infinity fails but the common feasible set is nonempty, its boundary contains a finite root of a nonzero input polynomial. Indeed the feasible set is closed, and with a negative $C$ it is bounded in the finite chart. An identically zero form imposes no constraint. The same test can be viewed as eight halfplanes on the unit circle of $(\cos 2\theta,\sin 2\theta)$.

For $C\ne0$ and $\Delta=B^2-AC\ge0$, the candidate is $t=(-B\pm\sqrt\Delta)/C$. To check another form with coefficients $a,b,c$, multiply by $C^2$ and test the sign of

$$ aC^2-2bCB+c(B^2+\Delta)\ \pm\ (2bC-2cB)\sqrt\Delta. $$

The coefficients belong to $\mathbb Q(\sqrt2)$. For $P+S\sqrt\Delta$, equal signs decide at once. For opposite signs the result has sign $\operatorname{sign}(P)\operatorname{sign}(P^2-S^2\Delta)$. Zero and repeated-root cases remain exact. For $C=0$, $B\ne0$, use $t=-A/(2B)$ and clear the positive squared denominator.

```sh
python3 fixed_foot_bearings.py
python3 fixed_foot_bearings.py --quaternions one-bad-pair.json --drop-index 8 --foot -9438/29819 -26026/29819 11079/29819
```

Each deletion of the [rational nine-axis packing](../packing-witness/nine-refined.json) admits a final bearing at its recorded clearance, including examples found at finite boundary roots. At the [maximal-centroid shared-foot control](centroid_instances.md), every retained line is more than $0.7669$ from the proposed rational foot, yet no bearing works at clearance $0.76536$ or the octagonal threshold. Even the form $G_4+2G_5$ is negative definite on $q^\perp$ in both cases: the checker verifies its first diagonal entry is negative and its determinant is positive. Indices are zero-based. The [neighborhood exclusion](blocked_extensions.md) goes further and permits the proposed foot and the retained axes to vary.
