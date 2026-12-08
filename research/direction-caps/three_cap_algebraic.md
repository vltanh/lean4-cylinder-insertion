# A uniform direction gap for every triple

At octagonal clearance $d=\sqrt{2-\sqrt2}$, any projective direction cap of slope $s=2^{-2^{120}}$ contains at most two axes. This explicit radius follows from the existing exclusions of all exact parallel triples. It gives a finite separation from triple-parallel limits in exact arguments. The bound is too small for ordinary numerical interval searches.

Fix one axis and express the other eight rotations by quaternions. On each of four charts per quaternion, scale a largest component to one. The other three components lie in $[-1,1]$. Write $N_i$ for the squared quaternion norm and $P_i,U_i,M_i$ for the quadratic numerators of its foot, direction, and moment. They are the three appropriate columns of the homogeneous rotation matrix, with $M_i/N_i=(P_i/N_i)\times(U_i/N_i)$. The fixed reference line has direction along the vertical. Include $t\in[0,1]$ with $t^2-4t+2=0$, so $t=d^2$.

For each pair set $E=N_iN_j$, $D=U_i\cdot U_j$, $C=P_i\cdot P_j$, and $B=M_i\cdot U_j+M_j\cdot U_i$. Impose
$$
 2(E-C)-tE\ge0,\qquad B^2-t(E^2-D^2)\ge0 .
$$
These are precisely the two clearance tests of the [repository decision problem](../../checkpoint/closure.md), and they retain parallel pairs. Each chart defines a compact basic closed set in $n=25$ real variables by $m=123$ integer polynomials. Their degrees are at most nine. Each column component and each $N_i$ has coefficient absolute sum at most four. Consequently the coefficient absolute sums of $E,D,C,B$ are bounded by $16,48,48,96$. The second inequality has coefficient absolute sum at most $96^2+16^2+48^2<2^{14}$, and the same bound covers every other input.

Number the selected three axes 1, 2 and 3, with axis 1 fixed. The nonnegative polynomial
$$
 g=U_{2x}^2+U_{2y}^2+U_{3x}^2+U_{3y}^2
$$
has degree at most four and coefficient absolute sum at most 64. It is positive at every feasible point because zero would give a parallel triple. This uses the full set of exact multiplicity exclusions indexed by the [checkpoint](../../checkpoint/ledger_snapshot.json).

On each nonempty chart, the minimum of $g$ is attained in a compact connected component. Theorem 1 of Jeronimo, Perrucci and Tsigaridas bounds a nonzero component minimum below by $(2^{4-n/2}\widetilde H^D n)^{-n2^nD^n}$, where $D$ is an even degree bound and $\widetilde H=\max(H,2n+2m)$. Taking $D=10$ and $H=2^{14}$ gives $g\ge2^{-2^{120}}$, since the base is below $2^{150}$ and $150\cdot25\cdot20^{25}<2^{120}$. [Published theorem](https://doi.org/10.1137/110857751)

If three directions lie in a cap of slope $s$, each direction makes a projective angle at most $2\arctan s$ with the first. As $N_i\le4$, this yields $g\le128s^2<s$, a contradiction at the stated slope. The argument applies to all labelings and all chart ties.
