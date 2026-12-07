# Degree-12 pair moments from compatible sets of tangent lines

The stored distributions use actual configurations of tangent lines to the unit sphere. Every pair within each configuration clears $383/500$. Their averaged edge distributions satisfy all 23 real symmetrized rotation-kernel moment blocks through degree 12 for a putative cardinality of nine.

| Distribution | Configurations | Edges per configuration | Certified normalized moment margin |
| --- | ---: | ---: | ---: |
| [Triangles](degree12-triangles.json) | 21 | 3 | $>10^{-7}$ |
| [Quartets](degree12-quartets.json) | 17 | 6 | $>10^{-7}$ |
| [Quintets](degree12-quintets.json) | 10 | 10 | $>10^{-7}$ |

Draw a configuration with probability proportional to its stored integer weight, then draw an unordered edge uniformly within it. For a quintet, choosing a uniformly random triangle or quartet first and then choosing an edge within it gives exactly the same edge distribution. Every edge of that quintet occurs in three triangles and three quartets. The quintet certificate therefore realizes a consistent family of distributions on subsets of sizes two through five. A three-point bound can still impose conditions on how multiple triangles sharing particular lines fit together in a nine-line configuration.

## Tangent frames and distances

The first pose in every configuration is the identity. The JSON stores the other poses in homogeneous integer quaternion coordinates $q=(w,x,y,z)$, followed by the integer weight. The normalized quaternion $q/\|q\|$ rotates the reference foot $e_y$ and direction $e_z$, giving a tangent line. The relative rotation of poses $p,q$ is represented by $\overline p q$. Quaternion scale cancels from the rotation matrix, which has rational entries.

For a relative quaternion put $a=w^2+z^2$ and $b=x^2+y^2$. All recorded edges have $ab>0$, so their two directions are nonparallel. In $ZYZ$ Euler coordinates,
$$
e^{i\alpha}=\frac{xz+wy+i(yz-wx)}{\sqrt{ab}},\qquad
e^{i\gamma}=\frac{wy-xz+i(yz+wx)}{\sqrt{ab}},\qquad
\cos\beta=\frac{a-b}{a+b}.
$$
The exact squared line distance $(\cos\alpha-\cos\gamma)^2$ is $4x^2z^2/(ab)$. The checker tests it on every edge in each individual configuration.

## Moment normalization and rational verification

Let $A_l$ be the average of the symmetric pair matrices in any block of the [rotation kernels](../rotation-kernel/proof.md). For nine actual rotations, expanding the Gram matrix of the sum of their representation matrices gives $I/8+A_l\succeq0$. The identity term accounts for nine diagonal terms among the $9\cdot8$ ordered off-diagonal terms. Symmetrization allows the same average to be computed on uniformly sampled unordered edges. The checker proves $I/8+A_l\succ 10^{-7}I$ for the stored distributions.

For order $m$ at degree $l$ set $B_m=\binom{2l}{l+m}2^{[m>0]}$. Apply a diagonal congruence with factors $\sqrt{B_m}/\lfloor\sqrt{B_m}\rfloor$. The square roots in the Wigner normalization then cancel. Each product of trigonometric coefficients uses orders $m,n$ of equal parity, so its denominator includes the integral power $(ab)^{(m+n)/2}$. The remaining half-angle factors use $a/(a+b)$ and $b/(a+b)$. These formulas let the verifier evaluate every transformed edge entry as a ratio of integers.

The checker rounds each transformed entry downward to a multiple of $10^{-10}$. In a block of size $k$, the symmetric rounding error has operator norm at most $k\,10^{-10}$ by the maximum absolute row sum. Subtracting that bound on the diagonal and verifying strictly positive rational elimination pivots certifies the claimed margin for the original matrices.

Run the standard-library [checker](check_frame_moments.py) with the certificate paths:

```sh
cd research/foot-distance-kernel
python3 check_frame_moments.py degree12-triangles.json degree12-quartets.json degree12-quintets.json
```
