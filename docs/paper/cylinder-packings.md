# Power-law lower bounds for cylinders tangent to a sphere

*The-Anh Vu-Le*

## Abstract

Let $R_n$ be the supremal common radius of $n$ infinite circular
cylinders tangent to the unit ball with pairwise disjoint interiors. We
prove $R_n\gg n^{-22/25}$, so $nR_n$ tends to infinity, answering
Problem 13.3 of Matić, Radoičić and Spomer. A nested construction yields
every exponent above $q_*=21/(21+5\log(14)/\log(91))$ and gives a bound
at $q_*$ with an explicit logarithmic factor. The construction uses a
fixed inclination at which a fifth-order term vanishes, and a modular
digit set that avoids nonzero cube differences. An exact rational
packing also gives $R_8>0.70667445568$.

## Introduction

Place equal parallel cylinders in a ring around a unit ball. Each
cylinder touches the ball and its two neighbors. In the perpendicular
cross-section, the axis centers form a regular polygon on a circle of
radius $1+r$. The side of that polygon has length $2r$, so
$2r=2(1+r)\sin(\pi/n)$. Figure [1](../figures/parallel-ring.png) shows
the eight-ring and the normalization to the unit circle. The common
radius is

$$\omega_n=\frac{\sin(\pi/n)}{1-\sin(\pi/n)}\sim\frac{\pi}{n}.$$

Matić, Radoičić and Spomer ask for the limit of $nR_n$ in Problem 13.3
of [\[3\]](https://arxiv.org/html/2610.13972v2). Here $R_n$ is the
supremal feasible common radius of $n$ infinite circular cylinders in
$\mathbb R^3$ tangent to the unit ball with pairwise disjoint interiors.
We prove that $nR_n$ tends to infinity. A concentric-sphere area
estimate gives the general upper bound $R_n=O(n^{-2/3})$
[\[1\]](https://arxiv.org/html/2611.00251v1).

![The cross-section of the parallel eight-ring and the normalized axis
feet. The highlighted chord gives the normalized clearance between the
highlighted neighbors.](../figures/parallel-ring.png)

*Figure 1. The cross-section of the parallel eight-ring and the
normalized axis feet. The highlighted chord gives the normalized
clearance between the highlighted neighbors.*

Put $Q=91$, $\beta=\log(14)/\log Q$ and define

$$q_L=\frac{21}{21+5\beta(1-5^{-L})},\qquad
 q_*=\frac{21}{21+5\beta},\qquad D=\frac{\log(Q14^5)}{\log 5}.$$

### Theorem 1

For each integer $L\ge1$ there is a constant $a_L>0$ such that
$R_n\ge a_L n^{-q_L}$ for all sufficiently large $n$.

### Corollary 2

For every $q>q_*$ there is a constant $a_q>0$ such that
$R_n\ge a_q n^{-q}$ for all sufficiently large $n$. In particular there
is such a bound at $q=22/25$, and $\lim_{n\to\infty}nR_n=+\infty$.

### Theorem 3

There is an absolute constant $a>0$ such that, for all sufficiently
large $n$,

$$R_n\ge a\,n^{-q_*}(\log n)^{-Dq_*}.$$

The exponent $q_*$ is approximately $0.877735$, and the logarithmic loss
$Dq_*$ is approximately $9.656351$. The range between the construction
and the upper bound leaves the sharp asymptotic order open.

Problem 13.2 of [\[3\]](https://arxiv.org/html/2610.13972v2) asks for
the exact $R_n$ for $n\ge5$. At $n=8$, Glazyrin’s Table 1 gives a lower
bound of $0.67149$ from a family of Ogievetsky and Shlosman. The
rational configuration in
Section [4](#a-rational-eight-cylinder-packing) gives the following
improvement.

### Theorem 4

$R_8>70667445568/10^{11}$.

The exact value of $R_8$ and the feasibility of nine cylinders of radius
$\omega_8$ are open.

## Normalized axes and the phase estimate

An axis of a radius-$r$ cylinder tangent to the unit ball has distance
$1+r$ from the origin. Divide all coordinates by $1+r$ so that the axes
are tangent to the unit sphere. A normalized axis is $p+\mathbb Rv$,
where $\lVert p\rVert=\lVert v\rVert=1$ and $p\cdot v=0$. Two radius-$r$
cylinders have disjoint interiors exactly when their physical axes are
at distance at least $2r$. Indeed an intersection of the open
$r$-neighborhoods implies that two axis points are less than $2r$ apart,
and the midpoint of any such pair lies in both neighborhoods.
Consequently a normalized clearance $d\in(0,2)$ yields radius

$$r=\frac{d}{2-d}$$

by dilation by $1+r$. In particular it yields a lower bound of $d/2$.

Choose $c=\sqrt{2/3}$ and $s=\sqrt{1/3}$. At longitude $\lambda$ use the
orthonormal frame

$$\begin{aligned}
 v_\lambda&=(s\cos\lambda,s\sin\lambda,c),\\
 t_\lambda&=(-\sin\lambda,\cos\lambda,0),\\
 n_\lambda&=(-c\cos\lambda,-c\sin\lambda,s).
\end{aligned}$$

The foot at angle $\tau$ is
$p_{\lambda,\tau}=n_\lambda\cos\tau+t_\lambda\sin\tau$. Let
$h=\lambda'-\lambda$ and put

$$f(h)=2\arctan(c\tan(h/2)),\qquad g(h)=f(h)-ch.$$

Rotate the midpoint of the longitudes to zero. A common normal for the
directions at $-h/2$ and $h/2$ is $w=(-c,0,s\cos(h/2))$, with
$\lVert w\rVert\le1$. Write $\theta=f(h)/2$ and
$A=\cos(h/2)/\cos\theta$. The projections of the two axis points on $w$
are $A\cos(\tau+\theta)$ and $A\cos(\tau'-\theta)$, respectively,
independent of the location of the points along the axes. The absolute
difference is

$$2A\left|\sin\frac{\tau+\tau'}{2}\right|
     \left|\sin\frac{\tau'-\tau-f(h)}{2}\right|.$$

For $|h|\le1/4$ and $|\tau-\pi/2|,|\tau'-\pi/2|\le1/4$, both $A$ and
$\sin((\tau+\tau')/2)$ are at least $3/4$, and $|\theta|\le1/4$. Using
$|\sin u|\ge|u|/2$ for $|u|\le\pi/2$ gives a clearance of at least
$|\tau'-\tau-f(h)|/4$. The projection proof applies also to parallel
axes when $h=0$.

Write $b=c/36$. For $|h|\le1/4$ the phase satisfies

$$|g(h)-bh^3|\le |h|^7,\qquad |g'(h)|\le4b|h|^2 .$$

In fact $f'(h)=6c/(5+\cos h)$ and $g'(h)=c(1-\cos h)/(5+\cos h)$. The
latter bound follows from $1-\cos h\le h^2/2$ and $5+\cos h\ge5$ in this
interval. To check the first bound, write $\cos h=1-h^2/2+h^4/24+E(h)$,
where $|E(h)|\le |h|^6$ by Taylor’s theorem. The quadratic and quartic
terms cancel in

$$(5+\cos h)(1+h^2/12)-6
   =h^6/288+(1+h^2/12)E(h).$$

Thus $|f'(h)-c-3bh^2|\le |h|^6$, using $5+\cos h\ge4$ and $c\le1$. The
mean value inequality between $0$ and $h$ proves [the phase
estimate](#normalized-axes-and-the-phase-estimate).

In reduced coordinates $x=\lambda$, $y=\tau-\pi/2-c\lambda$, the
projection bound is $|\Delta y-g(\Delta x)|/4$.

## The digit construction

Use Lewko’s radix-$91$ units alphabet [\[2,
Theorem 4\]](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v22i1p32)

$$B=\{3,19,23,25,29,35,41,47,66,72,78,84,88,90\}.$$

If $a,b\in B$ and $a-b\equiv t^3\pmod Q$, then $t\equiv0\pmod Q$. This
is a finite check over $a,b$ and $0\le t<Q$. For $k\ge1$, put $H=Q^{4k}$
and restrict the base-$Q$ digits of the height index $j$ in positions
$0,3,\ldots,12k-3$ to $B$. If $j'-j=t^3$ with $0<|t|<H$, write $t=Q^r u$
with $Q\nmid u$. Then $r<4k$. The bottom $3r$ digits of $j,j'$ agree, so
the difference in position $3r$ is $u^3$ modulo $Q$. This contradicts
the units-alphabet property.

Take $\kappa>0$ sufficiently small. At scale $k$ use the spacings
$u=\kappa Q^{-7k}$ and $\gamma=bu^3$ with horizontal extent $X=Hu$. Each
pair $(i,j)$ with $0\le i<H$ specifies the reduced coordinates
$(iu,j\gamma)$. For distinct pairs the integer $j'-j-(i'-i)^3$ is
nonzero, including when $i=i'$. Since $X^7=\kappa^4u^3$, shrink $\kappa$
so that $X^7\le\gamma/4$. Then [the phase
estimate](#normalized-axes-and-the-phase-estimate) gives

$$|\gamma(j'-j)-g(u(i'-i))|\ge 3\gamma/4.$$

### Nested blocks and their clearance

Let $k_0=0$ and $k_1,\ldots,k_L$ be positive integers with
$k_{\ell+1}\ge5k_\ell+1$. Use the corresponding
$u_\ell,\gamma_\ell,X_\ell$ at level $\ell$. Horizontally choose
$0\le i_\ell<Q^{4k_\ell}$. Choose
$0\le j_\ell<Q^{21(k_\ell-k_{\ell-1})-1}$ with the specified restricted
digits. The exponent $21(k_\ell-k_{\ell-1})-1$ is at least $12k_\ell$,
so all the restricted positions occur. Form the point

$$(x,y)=\left(\sum_{\ell=1}^L u_\ell i_\ell,\,
              \sum_{\ell=1}^L \gamma_\ell j_\ell\right).$$

The horizontal sum is bounded by $2X_1$. The vertical contribution at
level $\ell$ is bounded by $b\kappa^3Q^{-21k_{\ell-1}}/Q$, so the
vertical sum is bounded by $2b\kappa^3/Q$. Taking $\kappa$ small places
every point in the angular patch of
Section [2](#normalized-axes-and-the-phase-estimate).

For two distinct sequences let $\ell$ be the first level where the pairs
differ. Their differences there are $h$ horizontally and $v$ vertically.
The differences $\xi,\zeta$ in later levels satisfy
$|\xi|\le2X_{\ell+1}$ and $|\zeta|\le2\gamma_\ell/Q$ if $\ell<L$, and
vanish if $\ell=L$. In the first case $|h|+|\xi|\le2X_\ell$, so [the
phase estimate](#normalized-axes-and-the-phase-estimate) gives

$$|g(h+\xi)-g(h)|\le32b X_\ell^2 X_{\ell+1}\le 32\gamma_\ell/Q^3.$$

Together with [the one-scale separation
estimate](#the-digit-construction) and $2/Q+32/Q^3<1/4$, this proves
$|v+\zeta-g(h+\xi)|\ge\gamma_\ell/2\ge\gamma_L/2$. Thus the axes are
distinct and have pairwise clearance at least $\gamma_L/8$.

At level $\ell$ there are $4k_\ell$ restricted digits and
$21(k_\ell-k_{\ell-1})-1-4k_\ell$ unrestricted digits. Including the
horizontal choices, the total across the levels is

$$N=Q^{21k_L-L}14^{4\sum_{\ell=1}^L k_\ell}.$$

### Fixed depth

Fix $L$ and let $k_1=k\ge1$, $k_{\ell+1}=5k_\ell+1$. Then
$k_\ell=5^{\ell-1}k+(5^{\ell-1}-1)/4$ and
$\sum_{\ell=1}^L k_\ell=k_L\sum_{j=0}^{L-1}5^{-j}+O_L(1)$. It follows
from [the exact count](#nested-blocks-and-their-clearance) that
$N\asymp_L(Q^{21k_L})^{1/q_L}$. The counts for successive integers $k$
have fixed ratio. Choosing the first count at least $n$ and retaining
any $n$ axes gives clearance $\gg_L n^{-q_L}$. Dilation proves
Theorem [1](#theorem-1).

Since $q_L$ decreases to $q_*$, any $q>q_*$ exceeds $q_L$ for some $L$.
The integer inequality $14^{12}>91^7$ gives $\beta>7/12$ and
$q_3<1575/1792<22/25$, giving the rational exponent in
Corollary [2](#corollary-2). Since $q_1<1$, the depth-one bound gives
$nR_n\gg n^{1-q_1}\to+\infty$ and $R_n\gg\log(n)/n$.

### All final scales and the endpoint

For every $m\ge1$, start at $m$ and repeatedly send $a>5$ to
$\lfloor(a-1)/5\rfloor$. Read the resulting sequence in increasing order
to obtain $1\le k_1\le5$, $k_L=m$ and $k_{\ell+1}=5k_\ell+e_\ell$ with
$1\le e_\ell\le5$. The clearance proof applies since it only uses
$k_{\ell+1}\ge5k_\ell+1$. The identities and bounds

$$4\sum_{\ell=1}^L k_\ell=5m-k_1-\sum_{\ell=1}^{L-1}e_\ell,\qquad
 L\le1+\log_5 m$$

follow by telescoping and by $m\ge5^{L-1}$. Hence with $A_0=Q^{21}14^5$
and $E_0=Q14^5$ the count in [the exact
count](#nested-blocks-and-their-clearance) is at least

$$T(m)=\frac{A_0^m}{E_0 m^D}.$$

For large $n$ put $x=\log n$, $a_0=\log A_0$, and

$$H=1+\frac{2+D}{a_0},\qquad S=\log E_0+D\log H,\qquad
 m=\left\lceil\frac{x+D\log x+S}{a_0}\right\rceil .$$

When $x\ge\max(1,S)$ we have $\log x\le x$ and $m\le Hx$. Thus
$D\log m+\log E_0\le D\log x+S$. The lower ceiling bound gives
$m a_0\ge x+D\log x+S$, so $T(m)\ge n$. The upper ceiling bound gives
$m a_0\le x+D\log x+S+a_0$. Since $q_*a_0=21\log Q$, the clearance at
scale $m$ is bounded below by a positive constant times

$$Q^{-21m}=\exp(-q_* m a_0)\gg n^{-q_*}(\log n)^{-Dq_*}.$$

Retain any $n$ axes and dilate to obtain Theorem [3](#theorem-3).

## A rational eight-cylinder packing

For a nonzero quaternion $(a,b,c,d)$ put $S=a^2+b^2+c^2+d^2$ and use the
first two columns of its rotation matrix as foot and direction:

$$\begin{aligned}
 p&=S^{-1}(a^2+b^2-c^2-d^2,\ 2(bc+ad),\ 2(bd-ac)),\\
 v&=S^{-1}(2(bc-ad),\ a^2-b^2+c^2-d^2,\ 2(cd+ab)).
\end{aligned}$$

Take the orbits of the following quaternion frames under
$T(x,y,z)=(-y,x,-z)$ acting on both $p$ and $v$:

$$\begin{aligned}
 q_A&=(100000000,\ 50745414,\ -49193607,\ 24963500),\\
 q_B&=(18228305,\ -23605213,\ -5534999,\ 100000000).
 \end{aligned}$$

Use $T^k$ for $0\le k<4$. For each distinct pair let $w=v_i\times v_j$.
Exact rational arithmetic gives $w\cdot w>0$ and, with
$\rho=70667445568/10^{11}+10^{-12}$, gives

$$\left(\frac{2\rho}{1+\rho}\right)^2 (w\cdot w)
   < \big((p_i-p_j)\cdot w\big)^2 .$$

Division by $w\cdot w$ gives the squared axis distance. Dilation by
$1+\rho$ yields a feasible radius $\rho$, proving
Theorem [4](#theorem-4). Figure [2](../figures/cylinder-packings.png)
compares the witness with the regular ring.

![The parallel eight-ring and the rational quaternion packing around the
unit ball. The figure shows finite segments of the infinite cylinders.
Their colors identify the two quaternion orbits in the packing on the
right.](../figures/cylinder-packings.png)

*Figure 2. The parallel eight-ring and the rational quaternion packing
around the unit ball. The figure shows finite segments of the infinite
cylinders. Their colors identify the two quaternion orbits in the
packing on the right.*

### Coplanar directions

If the directions lie in a common two-dimensional plane, orient the
plane horizontally. Rotate each class of parallel axes about the
vertical so that all axes become parallel. Within a class the distances
are preserved. Between classes the distance before rotation is the
absolute height difference, since the projected lines meet. The same
height difference is a lower bound after rotation. Thus straightening
preserves tangency and can only increase the minimum distance. The
straightened feet lie on a unit circle. A shortest consecutive arc has
length at most $2\pi/n$, so its chord has length at most $2\sin(\pi/n)$.
The regular ring attains this bound. Thus the optimum for coplanar
directions is $\omega_n$.

Equality forces the straightened feet to form a regular polygon. A pair
of adjacent vertices from different original classes must have a
vertical chord, since its height difference is at least the common side
length. An odd regular polygon has at most one vertical edge and the
cyclic list of classes cannot change just once. For even $n$ there can
be two class changes, on opposite vertical edges, giving one parallel
class in each half. Conversely, independently rotating those two halves
about the vertical preserves equality because their height sets remain
separated by at least the common side length.

## Lean verification

The Lean development represents normalized axes by a unit foot and unit
direction with zero dot product. For distinct axes it requires the
squared distance between every pair of axis points to be at least the
squared clearance. The supremum in the proofs is the supremum of
feasible radii with normalized clearance $2r/(1+r)$.

The Challenge states these results under `CylinderPacking.Palomar`. The
Solution proves them from the library.

| Manuscript result | Declaration |
|:---|:---|
| Theorem [1](#theorem-1), fixed depth | `fixed_depth` |
| Corollary [2](#corollary-2), exponents above $q_*$ | `above_endpoint` |
| Corollary [2](#corollary-2), the exponent $22/25$ | `rational_exponent` |
| Corollary [2](#corollary-2), divergence of $nR_n$ | `scaled_radius_diverges` |
| Theorem [3](#theorem-3), logarithmic endpoint | `endpoint_with_log` |
| Theorem [4](#theorem-4), eight-cylinder witness | `eight_radius` |

The proof library covers the phase estimate, the modular cube exclusion,
uniform clearance over scale schedules, interpolation, and the rational
quaternion arithmetic. The coplanar classification and an independent
triangle-free graph proof of the logarithmic bound have proofs in prose.

## References

A. Glazyrin. Upper bounds for packings of cylinders around the unit
sphere. [arXiv:2611.00251v1](https://arxiv.org/abs/2611.00251v1), 2026.

M. Lewko. An improved lower bound related to the Furstenberg–Sárközy
theorem. *Electronic Journal of Combinatorics*, 22(1):P1.32, 2015.
[Article](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v22i1p32).

I. Matić, R. Radoičić and A. Spomer. Insertion and expansion of
cylinders around the unit ball.
[arXiv:2610.13972v2](https://arxiv.org/abs/2610.13972v2), 2026.
