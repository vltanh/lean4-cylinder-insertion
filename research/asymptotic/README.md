# A power-law lower bound for cylinders tangent to a sphere

Let $R_n$ be the largest common radius of $n$ non-overlapping infinite circular cylinders tangent to the unit ball. Set $Q=91$, $\beta=\log(14)/\log Q$, and $q_*=21/(21+5\beta)=0.8777346299\ldots$.

**Theorem.** For every $q>q_*$, there is a constant $A_q>0$ such that $R_n\ge A_qn^{-q}$ for all sufficiently large $n$. In particular,
$$
 R_n\gg n^{-22/25},\qquad nR_n\longrightarrow+\infty .
$$
At the endpoint the construction gives $R_n\gg n^{-q_*}(\log n)^{-9.656351\ldots}$, with the exact logarithmic exponent specified in the proof. All directions have the same inclination to the vertical. [Multiscale proof](multiscale.md)

Matić, Radoičić and Spomer ask for the limit in Problem 13.3. Problem 13.2 asks for the exact radii at each $n\ge5$. For that question we also give an explicit eight-cylinder packing and classify equality when all direction vectors lie in a common plane. [Original questions, §13](https://arxiv.org/html/2610.13972v2) · [Eight-cylinder certificate and coplanar directions](../eight-cylinder-expansion/README.md)

Glazyrin records the general upper bound $R_n=O(n^{-2/3})$. The bounds here leave the sharp order between that upper bound and the construction above. [Glazyrin, Introduction](https://arxiv.org/html/2611.00251v1)

The one-scale construction below proves $R_n\gg n^{-q_1}$, where $q_1=21/(21+4\beta)<9/10$. It supplies the building block for the stronger theorem. A separate argument using a triangle-free graph gives the original $\Omega(\log n/n)$ bound. [Probabilistic proof](logarithmic-proof.md)

## An exact formula for the axes

Fix $c=\sqrt{2/3}$ and $s=\sqrt{1-c^2}$. For longitude $\lambda$ let
$$
 v_\lambda=(s\cos\lambda,s\sin\lambda,c),\quad
 t_\lambda=(-\sin\lambda,\cos\lambda,0),\quad
 n_\lambda=(-c\cos\lambda,-c\sin\lambda,s).
$$
These are orthonormal. The line with direction $v_\lambda$ through $p_{\lambda,\tau}=n_\lambda\cos\tau+t_\lambda\sin\tau$ is tangent to the unit sphere. For two distinct longitudes in a small interval, write $h=\lambda_j-\lambda_i$, and define
$$
 f(h)=2\arctan\!\big(c\tan(h/2)\big).
$$
Rotating about the vertical sends the longitudes to $-h/2,h/2$. A unit vector perpendicular to both directions is
$$
 w=\frac{(-c,0,s\cos(h/2))}{\sqrt{c^2+s^2\cos^2(h/2)}}.
$$
With $\theta=f(h)/2$, the two feet have projections $\cos(\tau_i+\theta)$ and $\cos(\tau_j-\theta)$ on $w$. The distance between the lines is thus exactly
$$
 2\left|\sin\frac{\tau_i+\tau_j}{2}\right|
  \left|\sin\frac{\tau_j-\tau_i-f(h)}{2}\right|.
$$
At equal longitude the axes are parallel. Their distance is the chord $2|\sin((\tau_j-\tau_i)/2)|$, which is at least the displayed expression with $f(0)=0$.
In a fixed small neighborhood of $(0,\pi/2)$, both cases give distance at least $C_0|\tau_j-\tau_i-f(h)|$ for an absolute $C_0>0$.

The Taylor expansion through degree five is
$$
 f(h)=ch+\frac{c(1-c^2)}{12}h^3+
       \frac{c(1-c^2)(2-3c^2)}{240}h^5+O(h^7).
$$
It follows by substitution in the Taylor series for tangent and arctangent. The selected inclination cancels the fifth-order term. With $b=c(1-c^2)/12>0$, choose fixed $C>0,h_0>0$ for which $|f(h)-ch-bh^3|\le C|h|^7$ when $|h|\le h_0$.

For explicit constants one can take $C=1$ for $|h|\le1/4$. Indeed,
$$
 f'(h)=\frac{6c}{5+\cos h},\qquad b=c/36 .
$$
Write $\cos h=1-h^2/2+h^4/24+E$, with $|E|\le |h|^6/720$. In $(5+\cos h)(1+h^2/12)-6$ the quadratic and quartic coefficients vanish, leaving $h^6/288+(1+h^2/12)E$. Since $5+\cos h\ge4$, integration gives the stated remainder. Also $|g'(h)|=c(1-\cos h)/(5+\cos h)\le c h^2/10\le4b h^2$ here, for $g(h)=f(h)-ch$. In the patches $|h|\le1/4$, $|\tau_i-\pi/2|\le1/4$, the projection estimate holds with $C_0=1/4$ by $|f(h)|\le|h|$ and the elementary sine chord bound. These estimates allow $\kappa=1/16$ below.

## An integer construction

Set
$$
 B=\{3,19,23,25,29,35,41,47,66,72,78,84,88,90\}\subset\mathbb Z/91\mathbb Z.
$$
Lewko gives this digit alphabet in the proof of Theorem 4 of *An improved lower bound related to the Furstenberg–Sárközy theorem*. The nonzero cubes modulo $91$ are disjoint from the differences $B-B$. It can be checked by comparing $x^3\bmod 91$ for $x=0,\ldots,90$ to $(a-b)\bmod 91$ for $a,b\in B$. [Lewko, Theorem 4](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v22i1p32/pdf/)

For $k\ge1$ put $H=Q^{4k}$. Let $S_k$ consist of the $0\le j<Q^{21k}$ whose base-$Q$ digits in positions $0,3,\ldots,12k-3$ belong to $B$, with the units digit in position zero. Its remaining $17k$ digits are unrestricted, giving $|S_k|=14^{4k}Q^{17k}$.

For any $j,j'\in S_k$ we have
$$
 j'-j\ne m^3\qquad(0<|m|<H).
$$
To prove this, let $r$ be the greatest integer such that $Q^r$ divides $m$. The bound $0<|m|<H$ gives $r<4k$, and squarefreeness of $Q=7\cdot13$ gives $(m/Q^r)^3\not\equiv0\pmod Q$. If $j'-j=m^3$, the lower $3r$ digits agree and the digit difference in position $3r$ is congruent modulo $Q$ to the nonzero cube $(m/Q^r)^3$. Both digits are in $B$, a contradiction.

## Counting and clearance

Choose a small fixed $\kappa>0$ with $C\kappa^4\le b/4$, and put
$$
 u=\kappa Q^{-7k},\qquad \gamma=bu^3.
$$
For every $0\le i<H$ and every $j\in S_k$, take the line with
$$
 \lambda=iu,\qquad \tau=\frac\pi2+c\lambda+\gamma j.
$$
The ranges satisfy $0\le\lambda\le\kappa Q^{-3k}$ and $0\le\gamma j\le b\kappa^3$. Shrinking $\kappa$ places all pairs in the neighborhood of the angular lower bound.

For distinct index pairs $(i,j),(i',j')$, the integer $D=j'-j-(i'-i)^3$ is nonzero. This follows from the digit argument for distinct horizontal indices, and from $j'\ne j$ for equal indices. With $h=(i'-i)u$, we have
$$
 |\tau'-\tau-f(h)-\gamma D|
 \le C(Hu)^7=C\kappa^4u^3\le\gamma/4.
$$
All pairwise line distances are therefore at least $3C_0\gamma/4$.

The construction gives exactly
$$
 H|S_k|=(14^4Q^{21})^k
$$
axes with clearance at least $C_1Q^{-21k}$ for an absolute $C_1>0$. Write $K=14^4Q^{21}$. For every sufficiently large $n$, take the smallest $k$ with $K^k\ge n$. Then $K^k<Kn$ and $Q^{-21k}=(K^k)^{-q}$ with $q=q_1=21\log Q/\log K$. Retaining any $n$ lines gives clearance at least $C_1 K^{-q}n^{-q}$.

For an achieved clearance $d\in(0,2)$, dilate the lines about the origin by $2/(2-d)$ and thicken them to radius $d/(2-d)$. They now have axis distance $1+d/(2-d)$ from the origin and pairwise separation at least twice the radius. This proves the stated cylinder bound.

## Verification

Run both checkers from the repository root.

```sh
python3 research/asymptotic/verify.py
python3 research/eight-cylinder-expansion/verify_eight.py
```

The first checker exhausts Lewko's residue alphabet, reproduces the Taylor coefficients with rational arithmetic, checks the exponent comparisons, and tests the backward schedule identities at 2,048 final scales. The proof above covers every scale. The second checker verifies the eight orthonormal frames and all 28 strict rational separation inequalities.

The Lean files are uncompiled drafts. They contain proof scripts for the power bounds, the endpoint estimate, divergence, and the eight-cylinder lower bound, with no explicit proof placeholders. The formal packing predicate quantifies over every pair of points on the axes, including parallel axes. The original logarithmic lower bound follows in Lean from the single-scale construction. The independent graph argument and the coplanar-direction classification are given in the papers. [Geometry and one-scale proof](../../CylinderPacking/Asymptotic.lean) · [Cube digits](../../CylinderPacking/CubeDigits.lean) · [Problem 13.3](../../CylinderPacking/Iteration.lean) · [Fixed levels](../../CylinderPacking/Multiscale.lean) · [Endpoint](../../CylinderPacking/Endpoint.lean) · [Eight cylinders](../../CylinderPacking/EightWitness.lean)
