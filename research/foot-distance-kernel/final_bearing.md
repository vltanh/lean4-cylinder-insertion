# Eliminate the ninth direction for every placement of its foot

Fix eight tangent lines and a candidate ninth foot $p$. Write $D=2-\sqrt2$. After fixing the first foot at $e_y$, use stereographic coordinates for $p$ with $N=1+a^2+b^2$,
$$
p=(2a,a^2+b^2-1,2b)/N .
$$
Its separation from $e_y$ excludes the omitted pole and gives $DN\le4$. An orthonormal tangent basis is
$$
r=(1-a^2+b^2,2a,-2ab)/N,\qquad
s=(-2ab,2b,1+a^2-b^2)/N.
$$
It satisfies $p\times r=s$ and $p\times s=-r$. Directions are $r+t s$ for real $t$, together with $s$ at infinity. The scale of the direction is immaterial.

For old foot $p_i$, unit direction $u_i$ and moment $m_i=p_i\times u_i$, let $L(v)=u_i\cdot(p\times v)+m_i\cdot v$. The pair requires the foot chord inequality $|p-p_i|^2\ge D$ and
$$
L(v)^2+D(u_i\cdot v)^2-D|v|^2\ge0.
$$
Together these are exact for parallel and skew directions. Substituting $v=r+t s$ gives one quadratic $Q_i(t)=A_i+B_i t+C_i t^2$ for each old line.

The infinity direction works precisely if all $C_i\ge0$. Otherwise any nonempty feasible subset of the projective circle has a boundary where some nonzero $Q_i$ vanishes. A nonzero constant form in the affine coordinate can vanish only at infinity. Thus a finite test needs at most 16 real roots across the eight quadratics, including double roots, plus infinity. Every comparison retains equality.

The [generator](final_bearing_smt.py) clears denominators symbolically. At a linear root $-A_i/B_i$ it tests $B_i^2Q_j(-A_i/B_i)\ge0$. For $C_i\ne0$ and $K=B_i^2-4A_iC_i\ge0$, it tests $4C_i^2Q_j((-B_i\pm\sqrt K)/(2C_i))=U\pm V\sqrt K\ge0$. The sign comparison uses rational polynomial inequalities, splitting on the signs of $U,V$ before squaring.

Run from this directory

```sh
python3 anchor_instances.py --all-poses --projective --eliminate-bearing
python3 anchor_instances_control.py
```

The combined system has **23 bounded geometric coordinates**, plus $D$ and the closest-foot dot. A satisfying assignment gives a nine-line packing, and every packing is represented, including parallel axes and cases at equality. Optional direction-cap cuts apply only among the eight explicit directions and can be omitted. The control evaluates the generated predicates on the exact nine-line packing at its rational lower clearance, including a feasible choice for the eliminated direction.

The [eight-line control](blocked_extensions.md) supplies the complementary test. Its foot centroid permits a common ninth foot at the target, but no direction extends the eight lines.

The [standalone bearing decision](fixed_foot_bearings.md) uses exact arithmetic over $\mathbb Q(\sqrt2)$ on rational feet and frames. On nine positive-control deletions it recovers both finite boundary bearings and the infinity direction. In the blocked control a positive combination of just two of the eight quadratic constraints is negative definite, excluding every direction through the specified foot.


## Foot constraints on all 84 triples

The [three-foot theorem](../foot-triples/README.md) forces at least one dot product strictly below $51/200$ in each triple. The generator imposes all 84 disjunctions when the squared clearance is at least $366/625$. The last foot's stereographic denominator and the quaternion norm denominators are positive, so clearing them preserves strictness. These constraints cover parallel axes and all eight remaining closest-pair cubes.

In particular, for the two closest anchors $A,B$, every other foot must have dot product below $51/200$ with at least one anchor. Their spherical midpoint is at distance less than $57.32^\circ/2$ from each. By the triangle inequality, the open cap of radius $75.2^\circ-57.32^\circ/2=46.54^\circ$ about that midpoint contains none of the other seven feet.

At the same squared clearance, two incident foot angles at most 60 degrees force the opposite foot dot product below $3/20$. At most two such angles can meet one foot. The generated system includes the three possible choices of opposite edge for each triple and a degree bound at each vertex. [Conditioned triple proof](../foot-triples/two_neighbors.md)

The [cap theorem](../foot-triples/cap.md) also excludes the affine-plane normal and the three normalized pair midpoints as possible poles of a common cap of height $19/25$ for each triple. Their inequalities use the existing dot numerators and positive pose denominators. For example, for $x=p_i\cdot p_j\ge97/625$, the midpoint pole has dot $\sqrt{(1+x)/2}\ge19/25$ with both endpoints, so it must have dot strictly below $19/25$ with the third foot.
