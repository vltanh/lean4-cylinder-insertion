# A strict local maximum for nine movable axes

There is a packing of nine lines tangent to the unit sphere whose minimum distance lies strictly between **0.759276792179308** and **0.759276792179309**. It is a strict local maximum modulo common rotations. All nine lines can move, and exactly 21 of the 36 pairs attain the minimum. The octagonal insertion threshold is about 0.765366865. This result gives a lower bound on the global maximum and proves that small perturbations of this particular packing cannot achieve insertion.

The unique nonidentity symmetry is a half-turn about a diameter through the foot of line 8. It exchanges the other eight lines in four pairs. [Symmetry proof and replay](symmetry.md)

Rounding the pose coordinates also gives [explicit rational axes](../packing-witness/nine-local.json) with minimum distance above $0.759276792179308157$. The [distance checker](../packing-witness/README.md) verifies this lower bound directly. The local maximum itself is specified by an isolating box and a system of rational equations. [Box center and contact list](center.json)

## Coordinates and contact equations

An oriented frame with quaternion $q$ sends $e_y$ to the tangency foot and $e_z$ to the oriented direction. Use homogeneous quaternions. A common rotation puts the first line in the frame $(1,0,1,0)$. Each of the other eight frames has one nonzero component scaled to 1, leaving 24 free coordinates $x$. These charts cover a neighborhood of the packing in the full space of tangent lines modulo rotations. Line direction reversals and label permutations are discrete.

For a pair $e=(i,j)$, write $(w,b,c,z)=\overline q_i q_j$. In these coordinates its squared distance is

$$
f_e(x)=\frac{4b^2z^2}{(b^2+c^2)(w^2+z^2)}.
$$

Indeed, after sending the first frame to the identity, the squared norm of the cross product of the directions is $4(b^2+c^2)(w^2+z^2)/\lVert\overline q_i q_j\rVert^4$, and the squared signed triple product is $16b^2z^2/\lVert\overline q_i q_j\rVert^4$. The replay checks the denominators for every pair at the root enclosure. [Relative-frame clearance formula](../foot-distance-kernel/README.md#a-single-quaternion-chart-for-the-second-line)

Let $E$ be the 21 pairs in the data. Solve the following 46 equations for $(x,s,\lambda)$, using one weight per contact.

$$
 f_e(x)=s\quad(e\in E),\qquad
 \sum_{e\in E}\lambda_e\nabla f_e(x)=0,\qquad
 \sum_{e\in E}\lambda_e=1 .
$$

The exact center is the integer vector in the data divided by its recorded scale. The checker encloses the equations $F$ and their Jacobian on the closed max-norm ball of radius $r=2^{-76}$ about that center. It constructs a dyadic matrix $B$ and verifies $\lVert I-BF'\rVert_\infty<1/100$ on the ball and $\lVert BF(\mathrm{center})\rVert_\infty<r/10$. Thus $y\mapsto y-BF(y)$ maps the ball into itself and is a contraction. The derivative bound implies $B$ is nonsingular. The unique fixed point therefore solves the equations. All its weights are positive and every one of the 15 remaining squared distances exceeds $s$ strictly.

## Strict maximality

Keep $s$ and the weights at their certified values and write $g_e(x)=f_e(x)-s$. Consider

$$
 P(x)=\sum_{e\in E}\big(\lambda_e g_e(x)-\tfrac12 g_e(x)^2\big).
$$

At the root, $P=0$ and $\nabla P=0$. On the entire closed pose box of radius $2^{-26}$ about the recorded 24 pose coordinates, the checker proves $g_e<2\lambda_e$ and positive definiteness of

$$
 -\nabla^2 P=\sum_{e\in E}
 [\nabla f_e\nabla f_e^{\mathsf T}-(\lambda_e-g_e)\nabla^2 f_e].
$$

The pose box is convex. Strict concavity makes $P$ strictly negative everywhere else in it. If all contact distances were at least the root clearance, every summand of $P$ would be nonnegative. Hence every other pose in this box has a strictly smaller minimum distance. This proof includes symmetry-breaking motions of every line.

## Replay

Run from the repository root with Python 3, NumPy and assertions enabled.

```sh
python3 research/local-nine-optimum/check.py
```

All enclosures use integer endpoints on a grid of width $2^{-180}$. NumPy proposes an approximate inverse. The integer checks validate the resulting dyadic preconditioner. For the curvature test the checker bounds the norm of the symmetric interval error by its maximum absolute row sum, subtracts that scalar from the midpoint diagonal, and verifies positive Schur pivots with outward rounding. [Derivative formulas](critical.py) · [Interval checks](check.py)
