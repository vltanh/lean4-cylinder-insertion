# A degree-three moment inequality to test on eight lines

For this positive rotation kernel, the historical classification samples and packing controls that meet the eight-ring clearance satisfy a squared moment bound of $0.921$. A new eight-line example raises this value above $0.9608$. A uniform bound strictly below one on **every** compatible octet would exclude nine lines. The archive test gives no bound on octets outside the sample.

## Why a uniform bound would close the problem

Write $D_l$ for the real orthogonal representation of degree $l$, and form vectors $v(g)=(D_l(g)M_l^{1/2})_l$ with the Hilbert–Schmidt inner product. Each pose has squared norm $T=\sum_l\operatorname{tr}M_l$. The inner product of $v(g)$ and $v(h)$ equals the scalar kernel $F(g^{-1}h)$. For any eight poses define
$$
S_8=\frac1T\Big\|\sum_{i=1}^8 v(g_i)\Big\|^2
=8+\frac2T\sum_{1\le i<j\le 8}F(g_i^{-1}g_j).
$$
For nine arbitrary vectors of squared norm $T$, expansion gives
$$
\sum_{i=1}^9\Big\|\sum_{j\ne i}v(g_j)\Big\|^2
=7\Big\|\sum_{j=1}^9v(g_j)\Big\|^2+9T.
$$
At least one eight-deletion thus has $S_8\ge1$. If all nine axes met the target, that octet would also meet it.

## Explicit positive kernel

Use the normalized cosine and sine basis of the [rotation kernels](../rotation-kernel/proof.md). On each block let $M_l=D H_l D$, where $D$ has the diagonal factors $\sqrt{B_m}/\lfloor\sqrt{B_m}\rfloor$ given in the [moment verifier](local_frame_moments.md). Unlisted entries are zero.

| Degree | Orders | Matrix $H_l$ |
| --- | --- | --- |
| 1 | 1 | $[357537]$ |
| 2 | 0, 2 | $\begin{pmatrix}765&6109\\6109&48911\end{pmatrix}$ |
| 3 | 1, 3 | $\begin{pmatrix}8516&-27352\\-27352&87875\end{pmatrix}$ |

The two nontrivial determinants are $97034$ and $211596$. All three blocks have positive leading minors, and $T=10000127/10$. Substituting the transformed real matrix coefficients into $F$ yields rational values at homogeneous integer quaternions. The checker also covers the endpoint Euler angles $\beta=0,\pi$ by taking $\alpha=0$ and using the remaining rotation angle.

## Finite exact test

The archive convention puts the foot on $e_x$. Conjugating the poses by a quarter-turn about $e_z$ sends $(w,x,y,z)$ to $(w,-y,x,z)$ and gives the $e_y$ convention of the kernel verifier. For each eight-subset the checker compares all 28 distances with $d=\sqrt{2-\sqrt2}$ by integer squaring and evaluates $S_8$ with rational arithmetic. Counts include repeated octets from different controls.

| Source | Eight-subsets tested | Eight-subsets meeting $d$ |
| --- | ---: | ---: |
| Eight-line sign atlas | 88 | 88 |
| Nine-line single-edge exceptions | 7,857 | 1,746 |
| Nine-line chirality witnesses | 9,216 | 0 |
| Nine-line half-turn witnesses | 3,105 | 0 |
| Homogeneous relaxed witness | 1 | 0 |
| One-bad-pair control | 9 | 2 |
| Two direction-cap anchor controls | 18 | 4 |
| Two nine-line packing witnesses | 18 | 0 |

All 1,840 eligible historical samples satisfy $S_8\le920293/10^6$. A separate [eight-line control](octet-control.json), found by maximizing this particular kernel, has clearance greater than $d$ and $960819/10^6<S_8\le960820/10^6$. The [septet distribution](local_frame_moments.md) proves that replacing octets by septets cannot give this type of degree-12 pair-kernel contradiction. Whether the displayed octet inequality holds globally remains open.

Run the [checker](octet_kernel.py) using the [five archived inputs](octet-samples.zip) from the historical checkpoint identified in [IMPORT_STATUS.md](../../IMPORT_STATUS.md).

```sh
cd research/foot-distance-kernel
python3 octet_kernel.py octet-samples.zip one-bad-pair.json ../direction-caps/anchor-controls.json \
    ../packing-witness/nine.json ../packing-witness/nine-refined.json
python3 octet_kernel.py octet-samples.zip octet-control.json
```

## An eight-axis polynomial test

Run **python3 centroid_instances.py --octet-kernel** to generate the exact question whether eight target-separated lines can have $S_8\ge1$. It uses 21 bounded geometric coordinates. Seven additional inverse norms and the algebraic clearance are uniquely determined. The generator relabels the fixed first foot to maximize its dot with the sum of the eight feet, which is always possible. The centroid-deletion condition $|B|^2\ge1$ is omitted: its maximizing deletion can differ from that of the Fourier energy.

The [polynomial generator](octet_smt.py) writes $F$ on any relative quaternion as a homogeneous sextic with 20 monomials divided by the cube of its squared norm. This extends across parallel directions. **python3 octet_smt.py** checks it against the Euler formula on 255 rational quaternion inputs, including both parallel endpoint types. The emitted constraint is $7T+2\sum_{i<j}F(g_i^{-1}g_j)\ge0$. A proof that this system is infeasible would settle insertion in all parallel and sign classes at once. A feasible solution would disprove this particular octet bound. A 20-second direct solver run returned unknown.

## Neighborhoods certified by the sample tests

A rotation through angle $\theta$ changes the degree-$l$ representation in operator norm by at most $l\theta$: in an axis-adapted basis its eigenvalues are $e^{im\theta}$ for $-l\le m\le l$. Thus the normalized feature vector of an individual frame moves in norm by at most $L\theta$, with $L^2=\sum_l l^2\operatorname{tr}(M_l)/T=27846748/10000127$. By the triangle inequality, moving all eight frames changes $\sqrt{S_8}$ by at most $8L\theta$ when every rotation angle is at most $\theta$. Global rigid rotations are immaterial. The rational checker certifies $S_8<1$ throughout neighborhoods of radius **0.003 radians per frame** around all 1,840 eligible archived octets. This excludes those neighborhoods from the search for an eight-line arrangement with $S_8\ge1$. A nine-line configuration could contain other eight-line subsets.
