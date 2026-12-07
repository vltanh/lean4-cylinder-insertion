# Clearance bounds for 602 four-direction patterns

There are 1,461 canonical crossing patterns in the positive-circuit frame of four direction groups with at most two parallel pairs, using the width floors $45^\circ$, $99^\circ$ and $152^\circ$. The [integer certificates](projective-kernels.json) exclude 602 patterns at clearance $d=7653/10000$. These exclusions apply to every choice of four generic directions with the specified coorientation and to every placement of their unit tangency feet. Wider parallel pairs satisfy the same lower-width hypothesis. A larger sign cell inherits an exclusion whenever it contains a certified restriction.

| Parallel pairs | Canonical patterns excluded |
| --- | ---: |
| 0 | 1 |
| 1 | 23 |
| 2 | 578 |

## A common frame for four directions

Take the reference directions $a_0=e_1$, $a_1=e_2$, $a_2=e_3$, $a_3=-e_1-e_2-e_3$. Every positive circuit of four directions in general position is an invertible linear image of these four vectors up to positive rescaling. In fact, if $\sum_i\lambda_i u_i=0$ with every $\lambda_i>0$, choose $A$ with columns $\lambda_0u_0,\lambda_1u_1,\lambda_2u_2$. Then $Aa_i=\lambda_i u_i$ also holds for the last direction. Complementary determinant signs determine the necessary coorientation as in the [four-face proof](README.md).

Label the feet consecutively by group and endpoint. For an increasing pair of feet $p,q$ from distinct groups $i,j$, put $n_{pq}=a_i\times a_j$ and let $s_{pq}$ be its crossing sign. Write $L=\det(A)A^{-T}$. The actual unnormalized normal is a positive multiple of $Ln_{pq}$. For the nonnegative weights $c_{pq}$ in the certificate, add $s_{pq}c_{pq}n_{pq}$ to the load $b_p$ and subtract it from $b_q$. If all clearances are at least $d$ and the tangency feet are $x_p$, then
\[
d\sum_{p<q}c_{pq}\|Ln_{pq}\|\ \le\ \sum_p x_p\cdot Lb_p.
\]
Here and below the weighted sums of edge normals run over pairs in distinct groups.

## Using distances between feet

For two unit feet the identity $\|x_p+x_q\|^2+\|x_p-x_q\|^2=4$ gives $\|x_p+x_q\|\le1.848$ whenever their axes have clearance at least $d$. For a parallel pair with width at least $w$, the stronger bound is $2\cos(w/2)$. The [verifier](projective_kernels.py) checks rational upper bounds $1.848$, $1.300$ and $0.485$ at the three width floors using outward rational sine estimates.

Each certificate supplies integer vectors $r_{pq}$ on selected pairs of feet, which can belong to the same or different direction groups. Subtract each $r_{pq}$ from both of its endpoint loads, obtaining residual loads $v_p$. If $K_{pq}$ is the applicable rational bound on the foot sum, Cauchy–Schwarz gives
\[
\sum_p x_p\cdot Lb_p\ \le\ \sum_p\|Lv_p\|+\sum_{pq}K_{pq}\|Lr_{pq}\|.
\]

Define $P(t)=\sum_p|v_p\cdot t|+\sum_{pq}K_{pq}|r_{pq}\cdot t|$ and $Q(t)=\sum_{p<q}c_{pq}|n_{pq}\cdot t|$. The supported normals span three dimensions. Their planes partition space into pointed polyhedral cones on which $Q$ is linear. Each extreme ray is a cross product of two independent supported normals, up to scaling. The verifier evaluates $P$ and $Q$ on these rays with integer arithmetic. The maximum $q$ of $P/Q$ is strictly smaller than $d$. Convexity and positive homogeneity extend $P(t)\le qQ(t)$ to each whole cone. Averaging this inequality over $t=L^TX$ for uniform unit $X$ replaces every $|v\cdot t|$ by $\|Lv\|/2$. The preceding two inequalities now contradict clearance $d$ for every invertible $A$. The argument for nongeneric direction cells at the octagonal target uses the same small rigid group rotations and strict margin as the [tetrahedral verifier](README.md).

## Replay

From the repository root run `python3 research/four-direction-cells/projective_kernels.py`. The `--census` option also enumerates the canonical signature universe. In each certificate `cross` lists the zero-based index and weight of each supported edge, ordered lexicographically after omitting internal pairs. Each `loads` entry gives two foot indices and their integer vector $r_{pq}$.
