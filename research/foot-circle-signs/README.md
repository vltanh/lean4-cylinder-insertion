# Crossing signs for feet in a circle or latitude band

Let nine lines be tangent to the unit sphere with mutual distances at least
$d=\sqrt{2-\sqrt2}$. In the all-distinct and one-doublet rows, respectively 122 and 121
open sign classes force every set of seven tangency feet to lie outside every
latitude band of angular width $w$ with $2\sin(w/2)\le d\kappa/100$.
Here $\kappa=s/\sqrt{1+s^2}$ and $s=10^{-16}$ is the slope in the
[three-direction cap bound](../direction-caps/three_cap.md).
Wider bands give joint restrictions on the feet and the directions. These
statements constrain configurations within the indicated open sign classes.

## Circle identity

Fix a unit pole $n$, write $p_i=r_i v_i+h_i n$ with
$r_i=\cos\lambda_i>0$, $h_i=\sin\lambda_i$, and let $v_i$ have azimuth
$\phi_i$. At each foot use the orthonormal tangent basis $e_i=n\times v_i$,
$b_i=p_i\times e_i=-h_i v_i+r_i n$. Write the oriented direction as
$u_i=\cos\beta_i\,e_i+\sin\beta_i\,b_i$ and its moment as
$m_i=p_i\times u_i$. With $\delta=\phi_j-\phi_i$ the signed numerator is

$$
 W_{ij}=m_i\cdot u_j+m_j\cdot u_i
       =A_{ij}\sin(\beta_i+\beta_j)+B_{ij}\cos(\beta_i+\beta_j),
$$

$$
 A_{ij}=r_i r_j-(1-h_i h_j)\cos\delta,\qquad
 B_{ij}=(h_i-h_j)\sin\delta .
$$

Indeed $e_i\cdot e_j=\cos\delta$, $b_i\cdot b_j=r_i r_j+h_i h_j\cos\delta$,
and $b_i\cdot e_j+b_j\cdot e_i=(h_i-h_j)\sin\delta$.
At equal latitude, $B_{ij}=0$ and $A_{ij}=1-p_i\cdot p_j>0$ for distinct
feet. For pairwise skew lines, a common arbitrarily small change to all
$\beta_i$ preserves the finitely many strict signs and avoids phase
endpoints. Reversing each axis as needed puts $\beta_i$ in
$(-\pi/2,\pi/2)$. The sign on each pair is now the sign of the sum of two
real vertex weights $\beta_i,\beta_j$.

A positive-edge graph admitting real vertex weights with every pair sign
equal to the sign of their sum is a threshold graph. For a strict weight
representation, a vertex of largest absolute weight is joined to either all
other vertices or none. Conversely, build any graph with such a deletion
order in reverse, adding an isolated or a dominating vertex at each step.
Give successive vertices weights $-2^k$ or $2^k$ according to those two
choices. Rescaling all weights into $(-\pi/2,\pi/2)$ realizes the graph on
**any prescribed circle and any distinct prescribed feet on it** with
pairwise skew axes. This converse claims strict signs only. It assigns no
minimum distance.

Thus for concyclic feet a sign graph is possible exactly when reversing
individual vertex signs can make it threshold. Global reflection preserves
the property because complementing the graph negates all the weights.
For parallel classes cooriented by $u$, the perturbation
$u_i(t)=u\cos t+(p_i\times u)\sin t$ fixes the feet and realizes the
prescribed common internal sign with the appropriate choice of the sign of
$t$. All external nonzero signs persist. The circle restriction therefore
also applies to the parallel-limit labels of the catalogue.

## Pair tests at arbitrary latitudes

For a skew pair with projective direction angle $\theta_{ij}$, clearance
implies $|W_{ij}|\ge d\sin\theta_{ij}$. Whenever $A_{ij}>0$ and
$d\sin\theta_{ij}>|B_{ij}|$, the sign of $W_{ij}$ equals the sign of
$\sin(\beta_i+\beta_j)$. These certified pair signs must extend to a
switching-equivalent threshold graph. All certified sines are nonzero, so a
common arbitrarily small phase change handles zeros on untested edges and
the orientation endpoints.

Both tests have polynomial forms. For a nonzero pole vector $v$ set
$S=v\cdot v$, $H_i=v\cdot p_i$, $D=p_i\cdot p_j$,
$T=v\cdot(p_i\times p_j)$, and $R_i=S-H_i^2$. Assume $R_i,R_j>0$.
Multiplying the tests by positive denominators gives

$$
 S(1-D)-H_i^2-H_j^2+(1+D)H_iH_j>0,
 \qquad
 d^2(1-(u_i\cdot u_j)^2)R_iR_j>(H_i-H_j)^2T^2.
$$

In particular $v=(p_b-p_a)\times(p_c-p_a)$ puts any three distinct feet
on a common latitude. Three distinct points of the sphere cannot be
collinear. The pair tests can be used for each such choice of pole.

If all selected feet lie in a latitude band of width $w$, put
$\epsilon=2\sin(w/2)$. Their chord separation is at least $d$, so

$$
 (1-p_i\cdot p_j)-A_{ij}=
 (1-\cos(\lambda_i-\lambda_j))(1+\cos\delta)\le\epsilon^2,\quad
 A_{ij}\ge d^2/2-\epsilon^2,\quad |B_{ij}|\le\epsilon .
$$

For $\epsilon^2<d^2/2$, all edges with $d\sin\theta_{ij}>\epsilon$
therefore extend jointly to a switching-equivalent threshold graph. A cap
including a foot at its pole is covered by a limit of poles avoiding the
finitely many feet; strict test inequalities persist when the band width is
increased arbitrarily little. Alternatively, for a nontrivial subset and
$\epsilon^2<d^2/2$, a band reaching a pole cannot contain two feet, since a
pair involving the pole has chord at most $\epsilon<d$.

## Uniform band using the direction cap

The graph of weak edges $\sin\theta_{ij}\le\kappa$ is a matching. Two such
edges at the same vertex would put three directions in the cap of slope
$s$ centered at that vertex. This includes axes at the same direction.
Suppose $0\le\epsilon\le d\kappa/100$. Put $a=d^2/2-\epsilon^2>0$.
On a weak edge where $\sin(\beta_i+\beta_j)$ has zero or the wrong
prescribed sign, $|\sin(\beta_i+\beta_j)|\le\epsilon/a$. This follows
from the circle identity both for nonzero $W_{ij}$ and for a parallel pair
with $W_{ij}=0$ and either prescribed sign.
Move its phase sum across the nearest multiple of $\pi$ by an arbitrarily
small extra amount. Split this movement evenly between its two endpoints.
Each vertex moves at most once because weak edges are disjoint.

On a strong edge, $A_{ij}\le 2$, $|W_{ij}|>d\kappa$ and
$|\sin(\beta_i+\beta_j)|>(d\kappa-\epsilon)/2$. Its total phase change
is at most $\arcsin(\epsilon/a)$ plus the arbitrarily small extra amount.
For the claimed range, $d>3/4$, $\epsilon\le d/100$ and
$a>7d^2/16$. Hence $\epsilon/a<1/2$ and
$\arcsin(\epsilon/a)\le2\epsilon/a<9\epsilon$ for positive $\epsilon$.
The same weak inequality with $9\epsilon$ holds at zero.
Since $9\epsilon<(d\kappa-\epsilon)/2$, the unit Lipschitz bound for
sine preserves every strong edge sign. After these movements the sine sums
realize all the prescribed signs. They give a threshold graph after
reorienting axes as in the circle proof.

## Catalogue replay

The checker uses the nine-vertex representatives in the official catalogue
order. To test a subset, try each vertex $r$ as an isolated root. Switching
to isolate $r$ is unique up to switching every vertex, and the residual edge
bits are $g_{ij}\mathbin{\mathrm{xor}}g_{ir}\mathbin{\mathrm{xor}}g_{jr}$.
A threshold graph always has an isolated or dominating vertex. Switching a
dominating vertex alone makes it isolated and preserves the threshold
property on the remaining vertices. Thus trying all isolated roots and
repeatedly deleting an isolated or dominating vertex is exact. Each greedy
deletion is safe because threshold graphs are closed under induced
subgraphs.

| Largest subset compatible with one circle | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|
| All 1,024 classes | 1 | 122 | 613 | 252 | 36 |
| Open all-distinct classes | 0 | 122 | 613 | 252 | 31 |
| Open one-doublet classes | 0 | 121 | 613 | 252 | 31 |

For wider bands, the checker also tries every matching of edges on nine
vertices as a set of sign errors. For 260 of the 1,024 classes, no matching
of any size can convert the signing to one admitting a circle. Consequently,
if the nine feet of such a signing fit in a band with $\epsilon^2<d^2/2$,
at least two pairs sharing an axis satisfy
$\sin\theta_{ij}\le\epsilon/d$. These 260 classes include 259 open
all-distinct labels and 258 open one-doublet labels.

| Minimum number of edges in a repairing matching | 0 | 1 | 2 | 3 | 4 | Impossible |
|---|---:|---:|---:|---:|---:|---:|
| Classes | 36 | 114 | 228 | 261 | 125 | 260 |

From the repository root run

```sh
c++ -std=c++17 -O3 checkpoint/enumerate_chiralities.cpp -o /tmp/circle-labels
/tmp/circle-labels --up-to-reflection > /tmp/circle-labels.txt
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all research/foot-circle-signs/check.cpp -o /tmp/circle-count
/tmp/circle-count < /tmp/circle-labels.txt > /tmp/circle-count.csv
```

The output records every class, the number of its eligible subsets of each
size from five through nine, and the least number of flips supported on a
matching. A value of $-1$ indicates impossibility.
