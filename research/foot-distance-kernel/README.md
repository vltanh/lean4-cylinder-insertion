# A closest pair of feet and its extension problem

Every nine-line packing at clearance $a=7653/10000$ has two tangency feet with dot product strictly greater than $533/1000$. Their angular separation is below $58^\circ$. For a closest pair of feet the acute angle between those same line directions is below $38^\circ$. The first certificate below establishes the simpler bound $1/2$, which also enters the sign-cell replay. This includes parallel lines. The argument applies at the eight-ring threshold $d=\sqrt{2-\sqrt2}>a$.

## The rotation certificate

Use the repository’s [rotation kernels](../rotation-kernel/proof.md) with the reference foot along the $y$-axis and direction along the $z$-axis. In relative ZYZ Euler angles put $x=\cos\alpha$, $y=\cos\gamma$, $z=\cos\beta$. The foot dot product equals the rotation matrix’s $(2,2)$ entry, $xy-z\sin\alpha\sin\gamma$. A separated pair, including a parallel pair, has an Euler representation with $|x-y|\ge a$.

The certificate gives positive semidefinite Fourier blocks for a function $F$ on rotations. Write $T=F(I)$. Positive definiteness gives $\sum_{i,j}F(g_i^{-1}g_j)\ge0$. The checker establishes $F<-T/8$ throughout the closed pair domain
$$
 |x-y|\ge a,\qquad xy-z\sin\alpha\sin\gamma\le1/2 .
$$
If all pairs belonged to that domain the sum would be less than $9T-72T/8=0$.

Here are the symmetries and numerical details of the replay. Both the kernel polynomials $P,Q$ in $F=P+\sin\alpha\sin\gamma\,Q$ and the domain are symmetric in $x,y$. Flipping both cosine signs leaves them invariant because the two angular indices of each matrix entry have the same parity. Arrange $x\le y$ with $y\ge0$. For each cosine sign and sine-product sign, encode the two acute reference angles by $u,v\in[0,1]$ using their half-angle tangents. Then $\cos\theta=(1-u^2)/(1+u^2)$ and $\sin\theta=2u/(1+u^2)$. Multiply by positive denominators. The checker obtains rational tensor Bernstein coefficients on $[0,1]^2\times[-1,1]$. It rounds lower bounds down to multiples of $2^{-30}$ and subdivides closed intervals. A box closes if its kernel inequality is strict or if an assumed domain constraint is strictly violated. The four runs visit 517,248 boxes in total. No sampled optimizer output enters this check.

## The same pair has close directions

For a skew pair take a unit common normal $n$, signed so that $x=p\cdot n=m+h$ and $y=q\cdot n=m-h$ with $h\ge a/2$. Here $x,y$ are the two actual heights of the feet. Let $c=p\cdot q>1/2$. Neither foot can have height $\pm1$, since the other height would then have magnitude at least $c$ on the same side and the height difference would be below $1/2$. Put $s=m^2$. The absolute direction dot product is
$$
 \frac{c+h^2-s}{\sqrt{s^2-2(1+h^2)s+(1-h^2)^2}} .
$$
The numerator is positive: $|m|\le1-h$ gives $c+h^2-m^2\ge c-1+2h>0$. Differentiating with respect to $s$, the derivative has the sign of
$$
 (1-c)s+(1+h^2)(c+h^2)-(1-h^2)^2 .
$$
This is positive for $c\ge1/2$ and $h\ge a/2$, already at their lower endpoints. Thus the direction dot product in absolute value exceeds $(1/2+(a/2)^2)/(1-(a/2)^2)>757/1000>\cos(41^\circ)$. A parallel pair satisfies the same claim directly.

## A single quaternion chart for the second line

Fix the first line at the reference frame. Orient the second direction to make its dot product with the reference direction positive. In quaternion coordinates $(w,b,c,e)$, the two dot products imply $3(b^2+e^2)<w^2+c^2$ and $7(b^2+c^2)<w^2+e^2$, the latter using the weaker $3/4$ direction bound. In a unit quaternion, $b^2+e^2<1/4$ and $b^2+c^2<1/8$, so $w^2>5/8$. Normalize the dominant coordinate to $w=1$.

Reflections in the coordinate planes fixing the $y$-axis, applied to the whole arrangement, conjugate the relative rotation and realize each even sign change of $(b,c,e)$. Interchanging the two chosen lines gives the inverse relative rotation and negates all three coordinates. The resulting eight choices allow $b,c,e\ge0$. For a skew pair its squared clearance is
$$
 \frac{4b^2 e^2}{(b^2+c^2)(1+e^2)}.
$$
For the parallel boundary $b=c=0$ the squared clearance is $4e^2/(1+e^2)$. The dot-product inequalities first give $e^2<2/5$. The clearance formula and $d^2>4/7$ now give $c^2\le b^2$. Consequently $3e^2+2b^2<1$ and a second use of the clearance formula gives $c^2\le3b^2/4$. In particular $\tan(\pi/8)\le e<1/\sqrt3$.

The exact root-cell enumeration uses these inequalities and the full foot-chord and line-distance bounds. In the positive chart it leaves **13 closed cubes at side $1/8$**, **55 at $1/16$**, or **236 at $1/32$**. These cover only the relative pose of the second line. Seven other axes still have to be placed. For any chosen pose, every foot pair in the packing has dot product at most that of the two anchors, by the choice of closest feet.

Run from this directory with NumPy, SymPy and assertions enabled.

```sh
python3 check_foot_kernel.py sixty.json 1/2
python3 anchor_cells.py --depth 3 --list
```

## Thirteen exact extension systems

`anchor_instances.py INDEX` prints the corresponding SMT-LIB problem for indices 0 through 12. Try `python3 anchor_instances.py 0 --solve --timeout-ms 5000` with libz3 installed. A satisfying assignment gives the nine original tangent lines. Unsatisfiability for every index would settle insertion.

The seven free axes use unit quaternions. Choose their overall signs to make the real coordinate nonnegative. Reversing the line direction interchanges the sums $w^2+x^2$ and $y^2+z^2$, so $w^2+x^2\ge1/2$ can always be arranged. Label these axes by decreasing foot dot product with the first line. The common variable `cmax` is the chosen closest pair's foot dot product and upper-bounds all 36 foot dot products. The two division-free clearance inequalities are imposed on every pair, including parallel ones. The filter and formulas retain equality at the exact octagonal clearance.

## Excluded closest-pair cubes

The certificate **close-533.json** proves $c>533/1000$ for the closest pair at clearance $7653/10000$. Run **python3 check_foot_kernel.py close-533.json 533/1000**. At the exact eight-ring clearance this eliminates original cubes **5, 6, 10, 11 and 12** by pair geometry alone. The remaining eight are **0, 1, 2, 3, 4, 7, 8 and 9**. The underlying sign computation visits 7,176,656 boxes. The three cube-specific Fourier certificates below independently exclude 5, 10 and 11. With the sharp dot-product implications enabled, a 30-second Z3 run on each of the eight remaining extension systems returned unknown. None of those runs changes the ledger.

A second Fourier certificate gives a closest foot dot product strictly greater than $13/25$ at clearance $7653/10000$. Applying it to closed subdivisions of the original cubes excludes indices **6 and 12**. For cube coordinates $(b,c,e)$ with integer lower corner $(i,j,k)/n$, the upper bound on the dot product is $(S-R)/(S+R)$ with $S=n^2+(j+1)^2$ and $R=i^2+k^2$. This is monotone in each nonnegative squared variable. The index-12 exclusion also follows from the pair's own constraints. The generator retains the original indices for reproducible inputs.

The stronger dot-product bound puts the same two directions at an acute angle below $39^\circ$. The lower-clearance control in `anchor_control.py` places the repository’s exact nine-axis witness in cube 0, with second quaternion approximately $(1,0.02493,0.00014,0.41037)$. It verifies all 36 distances at the witness clearance after choosing the closest pair and normalizing every axis.

```sh
python3 check_foot_kernel.py close-52.json 13/25
python3 anchor_control.py
python3 root_ledger.py
```

For a faster replay, compile the optional C++17 subdivision backend and pass `--native /tmp/cylinder-bernstein.so` to the Python checker. Both backends use downward-rounded integer coefficients and the same closed midpoint boxes. Adding **--symmetry** checks the second sine sign by reversing the tilt coordinate in each of the three integer Bernstein arrays. It requires exact coefficient equality with the verified first sign, which saves one subdivision per cosine sign.

```sh
c++ -O3 -std=c++17 -shared -fPIC -fsanitize=undefined -fno-sanitize-recover=all bernstein_cover.cpp -o /tmp/cylinder-bernstein.so
```

## A sharp bound on the two dot products

Write $z=|u_i\cdot u_j|$, $c=p_i\cdot p_j$, $h=d/2$, and $z_0=(1-h^2)/(1+h^2)$. The following upper bound uses only the pair's clearance $d$ and the angle between its two directions.
$$
c\le
\begin{cases}
1-d\sqrt{1-z^2} & 0\le z\le z_0,\\
(1-h^2)z-h^2 & z_0\le z\le1.
\end{cases}
$$
To derive it, let $z$ be fixed, let $H$ be half the actual common-normal height difference, and let $s$ be the square of the mean height. The heights $m\pm H$ lie in $[-1,1]$. For a skew pair the largest possible foot dot at these heights is
$$
f(s)=s-H^2+z\sqrt{(1+H^2-s)^2-4H^2},\qquad 0\le s\le(1-H)^2 .
$$
For $0<z<1$, put $t=1+H^2-s$. Maximizing $1-t+z\sqrt{t^2-4H^2}$ over $2H\le t\le1+H^2$ gives $t=2H/\sqrt{1-z^2}$ if this is inside the interval, and $t=1+H^2$ otherwise. At fixed $s$ the original expression decreases with $H$ and the range of $s$ shrinks. Thus $H=h$ gives the clearance envelope, including its two endpoint limits. Each branch is attained by selecting the displayed mean height and compatible transverse bearings. At $z=1$ the parallel foot-chord formula gives the same bound. The first branch's unconstrained upper bound $1-d\sqrt{1-z^2}$ also holds globally. The extension generator includes these implications on all 36 pairs. On the closest pair it includes the stronger linear inequality from the second branch, since its acute direction angle is below $39^\circ$.

## A Fourier bound for one closest-pair cube

Designate the two closest feet by $A,B$. On a particular closed cube, first prove both $p_A\cdot p_B\le C$ and $F(A^{-1}B)\le K$. Every other pair has foot dot at most $C$ by choice of the anchors. It suffices to prove $F<-(9T+2K)/70$ on the unrestricted pair domain at that cutoff. The full sum has nine diagonal terms, two ordered terms for the anchor pair, and 70 other terms. These bounds make its sum negative.

The quaternion verifier evaluates the same symmetric powers of $SU(2)$ directly in the positive chart. For $q=(1,b,c,e)$ put $N=1+b^2+c^2+e^2$. In the degree-$2l$ monomial representation, the spin matrix has columns $(1+ie,-c-ib)$ and $(c-ib,1-ie)$ divided by $\sqrt N$. Its $m,n$ entry is $\sqrt{C_n/C_m}$ times the coefficient of $t^{l+m}$ in
$$
(1+ie+(-c-ib)t)^{l-n}\bigl(c-ib+(1-ie)t\bigr)^{l+n}/N^l .
$$
It agrees with the rotation verifier on rotations about $z$ and $y$, which generate $SO(3)$. The code takes real parts after the same cosine or sine change of basis. With $L$ the largest degree, it bounds the polynomial $N^L(K-F)$ on the cube by rational tensor Bernstein coefficients. Every surviving subbox must satisfy the original pair inequalities. An upper bound on its foot dot follows by monotonicity in the three chart coordinates. The unrestricted checker then handles the other 35 unordered pairs.

Run **root_ledger.py --verify** to recompute every listed cube exclusion. The optional **--native** argument selects the compiled backend above. Each **cube-XX.json** records its original cube coordinates, the cutoff $C$, the bound $K$, and the Fourier blocks.

A separate certificate treats parallel anchors. Orient both directions alike. Their relative rotation about $z$ has foot dot $c=\cos\theta$. Only the diagonal Fourier weights contribute, with factors $T_m(c)=\cos(m\theta)$. Bounding this univariate polynomial on the closed interval $[13/25,27/50]$ supplies $K$ in the preceding sum. Consequently a closest parallel pair must have foot dot strictly greater than $27/50$. Its replay command is **python3 check_foot_kernel.py parallel-54.json 27/50**.

The [parallel-pair sign test](parallel_signs.md) also forces the closest feet to have distinct directions on 354 of the 1,024 sign labels.

The optional **--cap-cuts** flag on **anchor_instances.py** adds the [triple-cap theorem](../direction-caps/three_cap.md). At slope $10^{-16}$ the graph of direction pairs within that angle has maximum degree one. The constraints use exact integer coefficients.

## An unrestricted nine-axis upper bound

Every packing of nine lines tangent to the unit sphere has clearance strictly below **0.786**. No assumption about parallel classes, contacts or chirality is needed. Set the foot cutoff to one, which includes every pair. The kernel in **nine-upper.json** satisfies $F<-F(I)/8$ throughout $|\cos\alpha-\cos\gamma|\ge 393/500$, for all tilt angles and both sine signs. The positive sum over nine rotations gives the contradiction. Parallel pairs are covered by the endpoint choice of Euler angles in the [rotation proof](../rotation-kernel/proof.md).

Run **python3 check_foot_kernel.py nine-upper.json 1**; the optional native backend uses the same integer subdivision. The four sign boxes together visit 6,846,248 nodes. This excludes that entire upper range simultaneously in all maximizing-graph searches.

The [degree-eight obstruction](degree_limit.md) gives 23 explicit skew pairs that prevent any uniform scalar kernel of degree at most eight from proving the target.
