# A lower limit for uniform two-point rotation bounds

For every nonzero scalar positive-type rotation kernel $F$ of degrees at most twelve, some pair of **skew** tangent lines with clearance at least $83746702/107357449>0.78007$ violates the proposed uniform bound $F(g)<-F(I)/8$. This minimum clearance exceeds the insertion target $d=\sqrt{2-\sqrt2}$. The obstruction applies even if a search over the coefficients uses unbounded precision.

## A distribution on admissible pairs

The 35 rows of [the degree-twelve certificate](degree-limit12.json) give positive integer weights with sum 9,999,999,999. For an entry $(s,i,j,w,q)$ and grid size $N$, put $u=i/N$, $v=j/N$. The Euler angles are specified by
$$
(\cos\alpha,\sin\alpha)=\frac{(s(1-u^2),2u)}{1+u^2},\qquad
(\cos\gamma,\sin\gamma)=\frac{(1-v^2,2v)}{1+v^2}.
$$
Set $z=\cos\beta=2w/N-1$, multiplying by $999999/1000000$ at either endpoint. All support pairs are skew. Their clearance is $\cos\gamma-\cos\alpha$. The distribution is on relative rotations of individual pairs. Simultaneous realization of the 35 rotations is unnecessary for testing a uniform inequality.

In the real harmonic basis of the [rotation proof](../rotation-kernel/proof.md#matrix-coefficients-and-conventions), let $D_l$ be the degree-$l$ representation, $B$ one of its admissible parity blocks, and $M$ the symmetric part of the probability-weighted mean of $D_l(g)$ on $B$. The checker verifies
$$
M+(1/8-1/1000000)I\succ0
$$
on every one of the 23 blocks. It uses a rational diagonal congruence to remove the square roots in the harmonic normalization and checks the leading principal minors exactly. The recurrence for angular powers starts from the displayed rational sine and cosine. Degree zero adds a nonnegative constant and satisfies the same matrix inequality.

If a positive-type kernel uses positive semidefinite coefficients on these blocks, its expectation therefore exceeds $(-1/8+1/1000000)F(I)$ whenever $F(I)>0$. At least one support point exceeds that bound.

## Why these blocks suffice for a uniform bound

Changing the orientation of a line acts on its frame by $h=R_y(\pi)$ on the right. Independently averaging this choice for the two lines replaces a Fourier matrix $A_l\succeq0$ by $P A_l P$, with $P=(I+D_l(h))/2$. This preserves a uniform off-diagonal upper bound and decreases the diagonal trace. The invariant vectors are precisely the cosine vectors in even degree and the sine vectors in odd degree. Replacing each foot by its antipode while retaining its direction is simultaneous central inversion of the lines. It acts on each frame by right multiplication by $R_z(\pi)$. Averaging this symmetry separates the even and odd indices. Real parts of the Fourier matrices in the real harmonic basis suffice.

Thus a nonzero unrestricted degree-twelve kernel satisfying a uniform bound $F(g)\le-F(I)/8$ would give a symmetrized kernel with that same negative upper bound, whose trace is at most $F(I)$. The distribution rules this out. The argument leaves room for inequalities coupling pairs which share an axis, conditional kernels for fixed anchors, and higher frequencies.

A [smaller degree-eight certificate](degree-limit.json) uses 23 pairs, all of clearance at least $66878/87061$, and proves a normalized margin of $1/10000$.

The [three-foot inequality](triple_cut.md) excludes the displayed distributions from any actual nine-line configuration. [Compatible local configurations](local_frame_moments.md) provide different distributions passing all the same degree-twelve pair moments.

Run from this directory

```sh
python3 check_degree_limit.py degree-limit12.json
python3 check_degree_limit.py degree-limit.json
```
