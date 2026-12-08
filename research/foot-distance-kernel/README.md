# A closest pair of feet and its extension problem

Every nine-line packing at clearance $a=7653/10000$ has two tangency feet with dot product strictly greater than $2197/4000$. The closest feet are below $56.69^\circ$ apart, and those same directions are below $35.42^\circ$ apart. The first certificate below establishes the simpler bound $1/2$, which also enters the sign-cell replay. This includes parallel lines. The argument applies at the eight-ring threshold $d=\sqrt{2-\sqrt2}>a$.

## The rotation certificate

Use the repository’s [rotation kernels](../rotation-kernel/proof.md) with the reference foot along the $y$-axis and direction along the $z$-axis. In relative ZYZ Euler angles put $x=\cos\alpha$, $y=\cos\gamma$, $z=\cos\beta$. The foot dot product equals the rotation matrix’s $(2,2)$ entry, $xy-z\sin\alpha\sin\gamma$. A separated pair, including a parallel pair, has an Euler representation with $|x-y|\ge a$.

The certificate gives positive semidefinite Fourier blocks for a function $F$ on rotations. Write $T=F(I)$. Positive definiteness gives $\sum_{i,j}F(g_i^{-1}g_j)\ge0$. The checker establishes $F<-T/8$ throughout the closed pair domain
$$
 |x-y|\ge a,\qquad xy-z\sin\alpha\sin\gamma\le1/2 .
$$
If all pairs belonged to that domain the sum would be less than $9T-72T/8=0$.

Here are the symmetries and numerical details of the replay. Both the kernel polynomials $P,Q$ in $F=P+\sin\alpha\sin\gamma\,Q$ and the domain are symmetric in $x,y$. Flipping both cosine signs leaves them invariant because the two angular indices of each matrix entry have the same parity. Arrange $x\le y$ with $y\ge0$. For each cosine sign and sine-product sign, encode the two acute reference angles by $u,v\in[0,1]$ using their half-angle tangents. Then $\cos\theta=(1-u^2)/(1+u^2)$ and $\sin\theta=2u/(1+u^2)$. Multiply by positive denominators. The checker obtains rational tensor Bernstein coefficients on $[0,1]^2\times[-1,1]$. It rounds lower bounds down to multiples of $2^{-30}$ and subdivides closed intervals. A box closes if its kernel inequality is strict or if an assumed domain constraint is strictly violated. The four runs visit 517,248 boxes in total. No sampled optimizer output enters this check.

## A second short pair of feet

At clearance at least $7653/10000$, at least two distinct unordered pairs of tangency feet have dot product greater than $1/3$. One pair may be chosen as the closest pair, and the other may share one of its endpoints. The statement includes parallel axes.

Use the rotation certificate [second-foot-pair.json](second-foot-pair.json). Write $T=F(I)$, let $b$ be the positive penalty recorded in the certificate, and put $C=-T/8-b/36$. The verifier proves $F<C$ throughout the pair domain with foot dot at most $1/3$ and $F<C+b$ throughout the domain with dot at least $1/3$. If only one unordered pair exceeded the cutoff, the two ordered copies of that pair would contribute at most $2b$ above the common cap. The full sum would be strictly less than $9T+72C+2b=0$, contrary to positive definiteness. The same contradiction applies if no pair exceeds it.

From this directory, after compiling the native verifier as described below, run

```sh
python3 check_foot_kernel.py second-foot-pair.json 1/3 1 --native /tmp/cylinder-bernstein.so --symmetry --combine
```

The four independent subdomain replays visit 28,513, 1,843, 535 and 17 boxes. At octagonal clearance $d$, each of the two foot chords has length below $\sqrt{4/3}<2d$. If either pair is parallel then its two sign rows agree at all outsiders by the [narrow-doublet argument](parallel_signs.md). On every sign label without such twins, both pairs are skew. Their direction angles are below $\arcsin(2/(3a))$ for $a=7653/10000$ by the [pair envelope](#a-sharp-bound-on-the-two-dot-products).

The closest-pair extension system imposes the resulting disjunction on all 35 pairs other than the anchors. Its clearance guard also covers regression runs with a smaller trial clearance.

## Two disjoint pairs and the Tammes octet

At clearance at least $7653/10000$, **every eight tangency feet contain a pair with dot product strictly greater than $s=(2\sqrt2-1)/7$**. In particular, among nine feet there are two vertex-disjoint pairs above this threshold. The square antiprism that attains the ordinary eight-point Tammes bound cannot occur even when its feet move independently through closed caps of chord radius $3/625$.

The eight-point Tammes theorem states that if all 28 dots are at most $s$, the feet form a square antiprism up to orthogonal symmetry. Write $z=\sqrt{s}$ and $r=\sqrt{1-s}$. The two horizontal squares have heights $\pm z$ and circumradius $r$, and their azimuths differ by $45^\circ$. See Dostert, de Laat and Moustrou, [Theorem 4.4](https://arxiv.org/pdf/2001.00256).

The [octet replay](tammes_octet.py) encloses each antiprism vertex within chord distance $1/5000$ of a rational reference foot by squaring rational coordinate bounds. It then exhausts all tangent bearings at all eight feet, allowing each reference foot to move independently by a chord of $1/200$. The [bearing interval proof](../foot-hulls/bearings.md) applies to any number of feet. The cap radii satisfy $3/625+1/5000=1/200$. Run `python3 tammes_octet.py` from this directory. The 6,915 pair-box tests exclude every choice, including parallel directions.

In the graph of foot dots strictly above $s$, deleting any one vertex of a nine-line packing therefore leaves an edge. This graph is triangle-free since $s>51/200$ and $7653^2/10000^2>366/625$, by the [three-foot theorem](../foot-triples/README.md). If its edges were pairwise intersecting, they would all meet a single vertex: for intersecting edges $ab,ac$, the only edge avoiding $a$ that meets both is $bc$. Deleting the common vertex would leave no edge. This proves the disjoint-pair claim.

The extension system encodes the two eight-foot disjunctions obtained by deleting either closest-pair anchor. Deleting any other foot retains the closest pair, whose dot exceeds $27/50$. At octagonal squared clearance `d2`, the exact cutoff satisfies $7s=3-2\,\mathrm{d2}$. The lower-clearance control uses the ordinary Tammes bound $s>653/2500$.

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

The [degree-eighteen certificate](close-54925.json) gives $c>2197/4000$ at clearance $7653/10000$. It yields the direction and foot angles above by the same-pair estimate. The refined ledger reports which additional descendants the bound excludes after applying the archived pose certificates at each grid width. Replay from this directory with the native verifier built above.

```sh
python3 check_foot_kernel.py close-54925.json 2197/4000 --native /tmp/cylinder-bernstein.so --symmetry --combine
python3 root_ledger.py --refinement-depth 6
python3 root_ledger.py --refinement-depth 7
```

The normalized pair cap is $-1/8$. If all foot dots were at most $2197/4000$, all 72 off-diagonal terms would lie strictly below this cap, contradicting positivity of the nine-frame sum. To retain precision, the checker subdivides the negative-cosine chart before rounding the kernel coefficients. Interchanging the two angular coordinates preserves all three fields in this chart, as checked coefficient by coefficient. It suffices to cover the lower half of the first coordinate and the quadrant where both are in their upper halves. The opposite cosine sign uses its whole chart. The three replays use 3,827, 6,801 and 3,507 full-degree boxes. The checker also compares the reflected sine-sign fields exactly.

On each high-degree box the checker may replace each Bernstein fiber by a quadratic minorant. It takes the endpoint coefficients and a central coefficient fitted at the middle grid index. Subtracting the largest upward error after degree elevation makes the quadratic a coefficientwise lower bound. Applying the construction in three coordinates preserves the pointwise lower bound by positivity of the Bernstein basis. A failed quadratic check returns to exact subdivision at full degree.

The [degree-twelve certificate](close-545.json) gives $c>109/200$ at clearance $7653/10000$. Writing $r=(7653/20000)^2$, the same-pair estimate gives $|u_i\cdot u_j|>(109/200+r)/(1-r)>\cos(36^\circ)$. The [rational trigonometric checks](anchor_cells.py) also verify $109/200>\cos(57^\circ)$. The two independent signs visit 38,131 and 3,559 Bernstein boxes. Run `python3 check_foot_kernel.py close-545.json 109/200 --native /tmp/cylinder-bernstein.so --symmetry --combine`. The extension generator now uses the degree-eighteen cutoff at the same clearance.

The certificate **close-54.json** proves $c>27/50$ for the closest pair, including skew pairs. Run **python3 check_foot_kernel.py close-54.json 27/50 --native /tmp/cylinder-bernstein.so --symmetry --combine**. The two independent sign domains visit 25,647 and 2,067 boxes. The second direction in the normalized chart consequently lies within $36.5^\circ$ of the first.

The certificate **close-533.json** proves $c>533/1000$ for the closest pair at clearance $7653/10000$. Run **python3 check_foot_kernel.py close-533.json 533/1000**. At the exact eight-ring clearance this eliminates original cubes **5, 6, 10, 11 and 12** by pair geometry alone. The [seven-outsider moment proof](anchored-moment/README.md) also excludes cubes **2, 4, 7, 8 and 9**. The remaining three are **0, 1 and 3**. The underlying sign computation visits 7,176,656 boxes. The three cube-specific Fourier certificates below independently exclude 5, 10 and 11. With the sharp dot-product implications enabled, a 30-second Z3 run on each of the eight extension systems surviving the earlier pair filters returned unknown. None of those runs changes the ledger.

A second Fourier certificate gives a closest foot dot product strictly greater than $13/25$ at clearance $7653/10000$. Applying it to closed subdivisions of the original cubes excludes indices **6 and 12**. For cube coordinates $(b,c,e)$ with integer lower corner $(i,j,k)/n$, the upper bound on the dot product is $(S-R)/(S+R)$ with $S=n^2+(j+1)^2$ and $R=i^2+k^2$. This is monotone in each nonnegative squared variable. The index-12 exclusion also follows from the pair's own constraints. The generator retains the original indices for reproducible inputs.

All closed dyadic cubes at $e\ge1/2$ are now excluded. Thus $\tan(\pi/8)\le e<1/2$. For a skew closest pair ($b>0$), the clearance equation implies $d^2(1+c^2/b^2)\le4e^2/(1+e^2)<4/5$, so $c^2/b^2<(2\sqrt2-1)/5$. For a parallel closest pair ($b=c=0$), the foot dot $(1-e^2)/(1+e^2)$ is strictly greater than $3/5$.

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

Every packing of nine lines tangent to the unit sphere has clearance strictly below **0.78437**. With foot cutoff one, the [degree-sixteen kernel](nine-upper-78437.json) satisfies $F<-F(I)/8$ whenever $|\cos\alpha-\cos\gamma|\ge78437/100000$, for every tilt and both sine signs. If nine lines had this clearance, the nine diagonal and 72 ordered off-diagonal terms would have negative sum, contradicting positive definiteness. The [rotation proof](../rotation-kernel/proof.md) gives Euler angles attaining the actual foot chord for each parallel pair.

Run the following from this directory with the compiled verifier described above.

```sh
python3 check_foot_kernel.py nine-upper-78437.json 1 --native /tmp/cylinder-bernstein.so --symmetry --combine
```

The two independent cosine-sign domains close after 64,083 and 8,491 boxes, respectively. Tilt reflection gives identical bounds on the other two domains. The checker rounds the kernel Bernstein coefficients down at 24 fractional bits so they fit its signed integer arrays. The geometric constraints retain their original 30-bit precision. The [degree-fourteen certificate for 0.78448](nine-upper-78448.json), the [degree-twelve certificate for 0.78465](nine-upper-78465.json) and the [earlier certificate for 0.785](nine-upper.json) replay with the same command and their respective filenames.

With **--combine**, let $h$ be the lower Bernstein array for the required strict inequality and $v$ the lower array for a condition that is nonpositive on the allowed pairs. The checker elevates $v$ to the same degree using exact rational Bernstein weights and rounds down. If there is a common scalar $t\ge0$ such that $h_i+t v_i>0$ at every coefficient, the box is excluded. The native implementation intersects the strict linear bounds on $t$ with 128-bit cross multiplication. Every factor is below $2^{60}$ in magnitude. The original separate sign tests remain available in either backend.

The [degree-twelve obstruction](degree_limit.md) gives 35 explicit skew pairs of clearance above 0.78007 that prevent any uniform scalar kernel of degree at most twelve from proving the target.

## Bounded coordinates for the seven remaining axes

With **anchor_instances.py --projective**, each outsider quaternion has the form $(w,x,y,1)$ and $|x|\le1$. For a unit quaternion before rescaling, the dot product of its foot with the first foot is $1-2(x^2+z^2)$. Two feet at clearance $d$ are at least $d$ apart, giving $x^2+z^2\ge d^2/4$. Reversing the line multiplies its quaternion on the right by $(0,0,1,0)$ and interchanges $|x|$ and $|z|$. Thus $z$ can always be chosen nonzero with $z^2\ge d^2/8$. Rescaling by $z$ puts the quaternion in the displayed chart. Its squared norm is at most $8/d^2$ and at most $4/(1-c_{\max})$, since $c_{\max}$ is the closest-foot dot product. This removes seven variables and seven unit-norm equations for every case, including the parallel strata. The complete input has 24 geometric variables and two scalar auxiliaries. **anchor_control.py** reconstitutes all seven axes exactly on the rational nine-axis packing.

## One system for the full closest-pair domain

One instance covers the remaining closest-foot poses. Run

```sh
python3 anchor_instances.py --all-poses --projective --cap-cuts
```

Write the normalized quaternion of the second line as $(1,b,bt,e)$, with $b,t,e\ge0$. For skew directions $b>0$, the squared line separation is exactly $4e^2/[(1+t^2)(1+e^2)]$. For parallel directions the earlier bounds force $b=c=0$; taking $t=0$ gives the exact parallel foot-chord formula as well. Put $D=2-\sqrt2$, $A=(1-27/50)/(1+27/50)=23/77$. In variables $s=e^2$, $j=t^2$, $v=b^2$, the exact projected pair domain is
$$
\frac D{4-D}\le s<A,\qquad
0\le j\le\frac{4s}{D(1+s)}-1,\qquad
0\le v<\frac{A-s}{1-Aj}.
$$

Indeed the clearance is equivalent to $D(1+j)(1+s)\le4s$. The strict foot-dot bound is $v+s<A(1+vj)$. The earlier quaternion bounds give $j\le3/4$ when $b>0$, so $1-Aj>0$, hence $s<A$. Conversely the displayed range has $j<3/4$ (substitute $s=A$ in its upper bound), and substituting $b=\sqrt v$, $c=b\sqrt j$, $e=\sqrt s$ gives a pair with the claimed clearance and foot dot. At $v=0$ multiple $j$ may represent the same parallel pair. The chart introduces no missing endpoint at the octagonal clearance. Linear interpolation gives a half-open unit interval for each of $s$ and $v$, and a closed unit interval for $j$. Subdividing the closed unit cube includes the boundary with closest-foot dot $27/50$ as a conservative enlargement.

The polynomial generator uses $t$ directly and clears the positive denominators. Together with the bounded projective coordinates for the other seven lines, it gives a single system with 24 geometric variables for every parallel multiplicity and sign choice. The open step is simultaneous placement of those seven lines.

The [finite final-bearing test](final_bearing.md) removes the last direction variable as well. **anchor_instances.py --all-poses --projective --eliminate-bearing** emits the full insertion problem in 23 bounded geometric coordinates and two scalar auxiliaries. The [centroid deletion](centroid_instances.md) has a rational shared-foot control, and [all ninth-line extensions near that control](blocked_extensions.md) are excluded by interval arithmetic.
