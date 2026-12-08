# Eight retained axes after maximal-centroid deletion

For the nine unit feet $p_i$ let $S=\sum_i p_i$ and select $q=p_j$ maximizing $|S-p_j|^2$. Write $B=S-q$ and $P=|B|^2$. Expanding all nine deletion norms gives $\sum_i|S-p_i|^2=9+7|S|^2$. Thus $P\ge1+7|S|^2/9\ge1$. Equivalently,

$$B\cdot q\le(P-8)/7,\qquad |B+q|^2\le E=9(P-1)/7.$$

This singles out an eight-axis feasibility test. Fix one retained foot and direction to $e_y,e_z$ by rotation. By relabeling, take the fixed foot to maximize $B\cdot p_i$ among retained feet, which implies $8 B_y\ge P$. Order the other seven by decreasing foot dot with $e_y$, allowing ties. The [bounded projective quaternion chart](README.md#bounded-coordinates-for-the-seven-remaining-axes) gives three coordinates per free axis. The SMT-LIB has 21 geometric variables, seven scalar inverse norms fixed by their positive denominators, and the isolated root $D=2-\sqrt2$. All 28 pairs have the non-strict foot-chord and reciprocal-product clearance inequalities, including parallel pairs.

The optional `--centroid-cap` retains the same 21 geometric variables. Set $X_i=\operatorname{dist}(-B,L_i)^2=|B+p_i|^2-(B\cdot u_i)^2$. Any possible deleted foot must clear $L_i$, so $\sqrt{X_i}+\sqrt E\ge\sqrt D$. This is exactly $D-X_i-E\le0$ or $4X_iE\ge(D-X_i-E)^2$. At $P=1$ the omitted foot is forced to $-B$.

The `--omitted-foot` option includes one shared unit vector $q$, adding two geometric degrees of freedom. It requires $(B+q)\cdot(p_i-q)\ge0$ for all retained feet, the exact maximal-deletion comparisons. It also requires $2-2p_i\cdot q-(u_i\cdot q)^2\ge D$, the squared distance from $q$ to each retained line. The missing line direction is still free. Every nine-axis solution induces a solution in all three versions, and these necessary conditions alone admit an exact control.

Run from this directory:

```sh
python3 centroid_instances.py --centroid-cap --timeout-ms 30000 --solve
python3 centroid_instances.py --omitted-foot
python3 centroid_instances.py --check-control
```

Z3 returned `unknown` on the 30-second centroid-cap run. The rational control resolves feasibility: after deleting index 8 (zero-based) from [the nine control quaternions](one-bad-pair.json), all 28 distances exceed $0.76537>d$, and $P>1.047$. The unit foot $q=(-9438,-26026,11079)/29819$ clears every retained line by more than $0.7669$. Each maximal-deletion comparison has slack greater than $1/250$. Deleting index 3 instead gives $P<0.804$, excluding that deletion choice. The [fixed-foot bearing test](fixed_foot_bearings.md) excludes every tangent direction through this particular $q$. The [independent extension certificate](blocked_extensions.md) excludes every ninth line throughout neighborhoods of both retained configurations.
