# Direction and cardinality bounds from rotation kernels

Let the axes be tangent to the unit sphere.

* At clearance \(153/200\), among nine axes there are two unit directions with absolute inner product greater than \(4/5\). Their unoriented angle is strictly below \(\arccos(4/5)\).
* At clearance \(153/200\), there are at most nine axes, including configurations with parallel pairs. At the eight-ring clearance the regular ring supplies eight axes.
* At clearance \(79/100\), there are at most eight axes, including configurations with parallel pairs. Equivalently, the maximum cylinder radius for a nine-cylinder packing is strictly below \(79/121\).

The first assertion cuts out the same continuous region in every all-skew chirality class. It leaves configurations containing a closer direction pair open.

## The two-point domain

Represent a tangent line using a rotation carrying the reference foot, direction and moment to its own frame. Take the reference foot along the positive y-axis and the direction along the positive z-axis, so the moment (foot cross direction) is the positive x-axis. For the relative rotation write

$$R=R_z(\alpha)R_y(\beta)R_z(\gamma),\qquad
x=\cos\alpha,\quad y=\cos\gamma,\quad z=\cos\beta.$$

The signed reciprocal product of the two lines is the sum of the (1,3) and (3,1) entries of the rotation. This equals $(x-y)\sin\beta$. Their direction dot product is $z$. The skew distance is consequently $|x-y|$.

For parallel directions with $\beta=0$, the relative rotation fixes $\alpha+\gamma$ and permits any $\alpha-\gamma$. Set the latter equal to $\pi$. Then $|x-y|=2|\sin((\alpha+\gamma)/2)|$, the chord between the feet. For $\beta=\pi$ the rotation fixes $\alpha-\gamma$. Set the sum equal to $\pi$ and obtain the foot chord $2|\sin((\alpha-\gamma)/2)|$. Thus a pair meeting the clearance always has Euler angles with $|x-y|\ge\delta$. These choices are pairwise descriptions of rotations already fixed by the frames.

## Positive kernels

Let $D_l$ denote the unitary degree-$2l$ symmetric power of the defining two-dimensional representation of $SU(2)$. It descends to $SO(3)$ since the power is even. For any positive semidefinite matrix $M_l$ and rotations $g_i$, the function $F(g)=\sum_l \mathrm{Re}\,\mathrm{tr}(M_lD_l(g))$ satisfies

$$\sum_{i,j}F(g_i^{-1}g_j)=\sum_l\mathrm{tr}\left(M_l A_l^*A_l\right)\ge0,
\qquad A_l=\sum_i D_l(g_i).$$

Write $T=F(I)=\sum_l\mathrm{tr}(M_l)$. With $N$ rotations, if every off-diagonal term satisfies $F<-T/(N-1)$, the same sum is strictly negative. The certificates for clearance \(153/200\) take \(N=9\) on \(\lvert z\rvert\le70711/100000\) and \(N=10\) on \(\lvert z\rvert\le1\). The [clearance certificate](nine-upper.json) takes \(N=9\) on \(\lvert z\rvert\le1\) at \(79/100\).

## Matrix coefficients and conventions

In the normalized monomial basis $e_m$ indexed by $-l\le m\le l$, put $C_m=\binom{2l}{l+m}$. Rotation around z acts as $e_m\mapsto e^{-im\alpha}e_m$. For y rotation let $c=\cos(\beta/2)$ and $s=\sin(\beta/2)$. Its $(m,n)$ matrix entry is $\sqrt{C_n/C_m}$ times the coefficient of $t^{l+m}$ in

$$(c-st)^{l-n}(s+ct)^{l+n}.$$

This follows by expanding the monomials under the spin rotation with columns $(c,-s)$ and $(s,c)$ in increasing weight order. If $m,n$ have the same parity, only even powers of $c,s$ occur, so the coefficient is a polynomial in $z$ via $c^2=(1+z)/2$ and $s^2=(1-z)/2$.

For $m>0$ define $a_m=1/\sqrt2$ and take the real cosine and sine basis vectors
$$v_m=a_m(e_{-m}+(-1)^m e_m),\qquad
w_m=i a_m(e_{-m}-(-1)^m e_m).$$
Set $a_0=1$, $v_0=e_0$ and $w_0=0$. Use the cosine vectors in even degrees $l$ and the sine vectors in odd degrees. Each row in a certificate gives $l$, the selected indices of one parity, and a symmetric integer matrix $H$. On these vectors take the block $M=EHE/10^6$ with $E_{mm}=1/(a_m\sqrt{C_m})$. Add the listed blocks, and use zero on the other components. The verifier checks positive definiteness of each $H$ by its leading principal minors.

Y rotation preserves the cosine and sine subspaces, as follows directly from the monomial formula or from reflection in the xz plane. Z rotation acts on $(v_m,w_m)$ as rotation through $m\alpha$. Thus on the chosen subspace the cosine-cosine angular factors multiply the chosen y-rotation block and the negative sine-sine factors multiply the opposite y-rotation block. This gives exactly

$$F=P(x,y,z)+\sin\alpha\sin\gamma\ Q(x,y,z).$$

The verifier builds $P$ and $Q$ using $\cos(m\alpha)=T_m(x)$ and $\sin(m\alpha)=\sin(\alpha)U_{m-1}(x)$. For a coefficient with indices $m,n$, the factors $E_{mm}E_{nn}a_ma_n\sqrt{C_n/C_m}$ simplify to $1/C_m$. Hence all polynomial coefficients are rational. The checker confirms both polynomials are symmetric in $x,y$.

## Exact sign verification

Set $H_0=-(N-1)P-T$ and $J=H_0^2-(N-1)^2(1-x^2)(1-y^2)Q^2$. Strict positivity of $H_0,J$ implies $F<-T/(N-1)$ for either choice of the sine signs. It suffices by symmetry to check \(y-x\ge\delta\) at the stated clearance \(\delta\).

The checker forms exact tensor Bernstein coefficients on the initial box and rounds each coefficient downward to a multiple of $2^{-27}$. The minimum coefficient is a pointwise lower bound by the nonnegative partition of unity. Midpoint de Casteljau subdivision computes lower bounds on both closed children, rounding every average downward. A box is discarded only for a positive lower bound or a strict separation from the domain. Initial coefficient magnitudes are checked before conversion to signed 64-bit integers. Subsequent averages preserve the range up to downward rounding between their integer inputs. The integer coordinate grid has 30 bisections per axis available, and the checker stops with failure if its depth cap of 75 is reached.

Run `python3 verify.py` with NumPy and SymPy from this directory. The verified subdivision counts are

| Certificate | Trace | Boxes for $H_0$ | Boxes for $J$ |
| --- | ---: | ---: | ---: |
| Nine, direction restriction | 3916378531/495000000 | 178761 | 629925 |
| Ten, unrestricted | 3689166347/420000000 | 38629 | 181713 |

The certificate inputs and final sign tests use exact integer and rational arithmetic. The floating-point search used to select the matrices is unnecessary for replay.

The [direction certificate](nine-direction-4-5.json) uses the same trace inequality with \(N=9\) and \(|z|\le4/5\). The ordered pair domain is parameterized by \(x=s-t,\ y=s+t\) with \(t\in[153/400,1]\) and \(s=(1-t)v,\ v\in[-1,1]\). This sends a closed box onto every ordered pair at the required clearance. Strict positivity of \(H_0\) and \(J\) on that box follows from Bernstein subdivision with coefficients rounded downward to multiples of \(2^{-44}\). Run `python3 check_direction.py` from this directory. Pass `39/50` to replay the [certificate at that cutoff](nine-direction-39-50.json).

The [stronger cardinality certificate](../four-antipodal/proof.md#matching-at-the-same-clearance) gives the same upper bound of nine at separation $3/4$. The matching argument below therefore also holds with the strict threshold $3/4$.

## A matching constraint in every remaining case

Let $L_1,\ldots,L_9$ be a hypothetical packing at the threshold and let $g$ be any orthogonal map about the origin. Construct a bipartite graph between the nine original axes and the nine images. Join $i$ to $j$ exactly when $\operatorname{dist}(L_i,gL_j)<153/200$. For a set $S$ on the left, its members and all right vertices outside its neighbor set $N(S)$ form a packing of $|S|+9-|N(S)|$ distinct lines. Coincident copies have distance zero and are adjacent. The ten-line theorem forces $|N(S)|\ge |S|$. Hall's theorem supplies a perfect matching for every $g$.

Take $g=-I$. Inversion interchanges the roles of the original and image axes, so the adjacency matrix is symmetric. Its diagonal vanishes since an axis and its own negative have distance two. A perfect matching therefore gives a permutation without fixed points, with each cycle following conflict edges. Since nine is odd there is an odd conflict cycle of length at least three. In a skew pair the inversion distance is $|x+y|$ in the Euler coordinates above. Every matched skew pair satisfies $|x+y|<153/200\le|x-y|$, hence $xy<0$. This conclusion also holds when the two original clearances meet the eight-ring threshold at equality.

For parallel axes the signed Euler normal formula is unnecessary. Both feet $p_i,p_j$ lie in the common transverse plane. At the eight-ring clearance the original chord satisfies $\|p_i-p_j\|\ge\sqrt{2-\sqrt2}$, whereas an inversion conflict is exactly $\|p_i+p_j\|<153/200$, equivalently $p_i\cdot p_j<(153/200)^2/2-1$. At equality with $153/200$ a copy pair is compatible and supplies no matching edge.

For a doublet choose a transverse unit vector $e$ bisecting its two feet, so the half-turn $g$ around $\mathbb R e$ exchanges its axes. When the feet are antipodal, choose $e$ perpendicular to them in their transverse plane. Each of the two left doublet vertices has exactly its coincident right copy as neighbor, because every other image is separated from that copy by at least the original clearance. The seven outsiders therefore admit a perfect matching among their images. For an outsider line $L$, its diagonal edge is present exactly when $2\operatorname{dist}(L,\mathbb R e)<153/200$. If $p$ is the endpoint on $L$ of such a perpendicular, the segment $[p,gp]$ passes through the rotation axis and is perpendicular to both $L$ and $gL$, with twice the original length. The same formula holds when $L$ intersects the axis or is parallel to it.

## A lower upper bound for nine axes

The [unrestricted nine-axis certificate](../foot-distance-kernel/README.md#an-unrestricted-nine-axis-upper-bound) verifies a smaller clearance over the full rotation domain using half-angle coordinates. It also covers parallel axes.
