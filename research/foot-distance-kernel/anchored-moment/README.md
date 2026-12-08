# Excluding closest-foot cubes with a seven-outsider moment

The certificates exclude **the entire original closest-foot cubes 2, 4, 7, 8 and 9**, including their boundaries and parallel outside axes. The anchor quaternion is $(1,b,c,e)$. Their lower corners are $(1,1,3)/8$, $(2,1,3)/8$, $(0,0,4)/8$, $(1,0,4)/8$ and $(1,1,4)/8$ and each cube has side $1/8$. The proofs use the independently certified lower bound $109/200$ for the closest foot dot at clearance $a=7653/10000$. The anchor also satisfies the exact octagonal clearance requirement. [Closest-pair certificate](../close-545.json)

## The squared norm

Let $g_0=I$ and $g_1=h$ be the anchor frames and let $g_2,\ldots,g_8$ be the other seven. The positive Fourier blocks define a normalized rotation kernel $K(g)=F(g)/F(I)$ and a real Hilbert-space feature $\Phi$ with $\langle\Phi(g),\Phi(v)\rangle=K(g^{-1}v)$ and $K(I)=1$. One may take the direct sum of the matrices $D_l(g)M_l^{1/2}$ with their real trace inner product. Choose the explicit reference frames $t_j$ and positive rational weights $w_j$ in the certificate, normalized to sum to one. Put
$$
\mu=\sum_j w_j\Phi(t_j),\qquad P(g)=\sum_j w_j K(t_j^{-1}g),\qquad V=\|\mu\|^2=\sum_j w_jP(t_j).
$$
The reference frames can be arbitrary. The seven outsiders would obey
$$
0\le\left\|\sum_{i=2}^8 \Phi(g_i)-7\mu\right\|^2
 =7+2\sum_{2\le i<j\le8}K(g_i^{-1}g_j)-14\sum_{i=2}^8P(g_i)+49V .
$$
For cube 9 the pair cap is $K<-249/2000$, the individual lower bound is $P>1881/50000$, and $V<0.038845$. Substitution gives an upper bound below $-0.0123$. The pair cap applies to all 21 outsider pairs, and each outsider must satisfy the constraints to both anchors. [Integer certificate](cube-09.json)

For cube 2 the closest dot is at most $2801/5000$, and the 21 outsider pairs have $K<-311/2500$. Each outsider has $P>741/20000$, and $V<0.037693$. The resulting upper bound is below $-0.0087$. Its pair-cap replay uses 19,357 and 1,385 boxes. [Integer certificate](cube-02.json)

For cube 4 the closest dot is at most $14/25$, again giving $K<-311/2500$. The 57 reference frames give $P>1837/50000$ and $V<0.037181430$. The squared norm is below $-0.00342$. The scalar and final-coordinate charts use 15,041 and 57,469 full Bernstein boxes. [Integer certificate](cube-04.json)

## A reference vector that depends on the anchor

Cube 8 has closest dot at most $2911/5000$. Its kernel satisfies $K<C=-2479/20000$ for every pair with dot at most this cutoff and clearance at least $a$. This includes the seven anchor–outsider pairs incident to $h$. Set $s=7/50$. With the reference frames, weights, $P$ and $V$ specified as above, use the reference vector $(1+s)\mu-s\Phi(h)$. Expanding the squared norm gives
$$
\begin{aligned}
0 &\le \left\|\sum_{i=2}^8 \Phi(g_i)-7\big[(1+s)\mu-s\Phi(h)\big]\right\|^2\\
&<7+(42+98s)C+49s^2+49(1+s)^2V
 -14(1+s)\sum_{i=2}^8\big[P(g_i)+sP(h)\big].
\end{aligned}
$$
The certificate proves $P(g_i)+sP(h)>1931/100000$ for every admissible $g_i,h$, and $V<0.017281919$. The resulting upper bound is below $-0.00288$. The root dot check uses 97 boxes. The two pair-cap checks use 40,631 and 2,825 boxes. [Integer certificate](cube-08.json)

The native checker first restricts the scalar chart's Bernstein field for $P(h)-3/250$ to the prescribed root, then subdivides the feasible anchor boxes. On each it bounds the homogeneous numerator from below and divides by an outward interval for $N_h^L$. It uses the same division for the outsider field $P(g)-[1931/100000-s(3/250)]$. The two certified lower bounds combine with weight $s$ at every product of an anchor box and an outsider box. The scalar and final-coordinate charts close with 17,091 and 28,117 full Bernstein boxes, respectively.

## Fine cells of cube 3

The cell with lower corner $(9,3,15)/32$ and width $1/32$ lies in original cube 3. Its anchor geometry bounds the closest-foot dot by $14/25$. The [fine-cell certificate](subcell-09-03-15.json) reuses the reference measure and threshold from cube 4. Both outsider charts satisfy the same potential bound across this new cube. The charts close after 12,095 and 10,507 Bernstein boxes respectively.

The [cell with lower corner $(10,3,14)/32$](subcell-10-03-14.json) uses an individual reference measure. Its closest-foot dot is at most $14/25$, its pair cap is $-311/2500$, and its outsider potential exceeds $2303/62500$. The two charts close after 22,671 and 26,497 Bernstein boxes.

For the cell with lower corner $(11,1,13)/32$, subdivision of the anchor geometry gives a closest-foot dot at most $2197/4000$. The degree-12 pair kernel gives a cap of $-24947/200000$ on this interval. Its two cosine domains require 20,455 and 1,655 boxes. The outsider potential exceeds $18207/500000$ on both quaternion charts after 12,001 and 32,489 boxes respectively. This closes the third of the 30 retained fine cells of original cube 3. [Certificate](subcell-11-01-13.json)

## Additional fine-cell exclusions

9 width-$1/32$ cells have individual seven-outsider certificates. Each row bounds the closest-foot dot on its entire closed cell. The pair cap and potential floor give a strictly negative squared-norm upper bound. The final column counts the full Bernstein boxes for the two outsider charts.

| Lower corner in units of $1/32$ | Closest-foot upper bound | Pair cap | Potential floor | Scalar / final chart boxes |
| --- | ---: | ---: | ---: | ---: |
| [(4, 3, 15)](subcell-04-03-15.json) | $2911/5000$ | $-2479/20000$ | $7523/200000$ | 6,917 / 12,433 |
| [(8, 0, 15)](subcell-08-00-15.json) | $561/1000$ | $-1243/10000$ | $2311/62500$ | 10,567 / 14,729 |
| [(8, 1, 15)](subcell-08-01-15.json) | $5612/10000$ | $-12445/100000$ | $18447/500000$ | 10,197 / 14,241 |
| [(8, 2, 15)](subcell-08-02-15.json) | $5629/10000$ | $-1240/10000$ | $37057/1000000$ | 12,451 / 22,251 |
| [(10, 0, 14)](subcell-10-00-14.json) | $69/125$ | $-249/2000$ | $18343/500000$ | 10,181 / 18,293 |
| [(10, 1, 14)](subcell-10-01-14.json) | $553/1000$ | $-1244/10000$ | $36717/1000000$ | 11,237 / 21,505 |
| [(10, 2, 14)](subcell-10-02-14.json) | $111/200$ | $-311/2500$ | $36669/1000000$ | 13,721 / 27,791 |
| [(10, 3, 13)](subcell-10-03-13.json) | $557/1000$ | $-311/2500$ | $36821/1000000$ | 12,007 / 24,807 |
| [(11, 0, 13)](subcell-11-00-13.json) | $2203/4000$ | $-3119/25000$ | $1803/50000$ | 28,533 / 38,791 |

## Additional fine-cell exclusions

12 width-$1/32$ cells have individual seven-outsider certificates. Each row bounds the closest-foot dot on its entire closed cell. The pair cap and potential floor give a strictly negative squared-norm upper bound. The final column counts the full Bernstein boxes for the two outsider charts.

| Lower corner in units of $1/32$ | Closest-foot upper bound | Pair cap | Potential floor | Scalar / final chart boxes |
| --- | ---: | ---: | ---: | ---: |
| [(4, 3, 15)](subcell-04-03-15.json) | $2911/5000$ | $-2479/20000$ | $7523/200000$ | 6,917 / 12,433 |
| [(7, 3, 15)](subcell-07-03-15.json) | $2911/5000$ | $-2479/20000$ | $36889/1000000$ | 17,479 / 51,029 |
| [(8, 0, 15)](subcell-08-00-15.json) | $561/1000$ | $-1243/10000$ | $2311/62500$ | 10,567 / 14,729 |
| [(8, 1, 15)](subcell-08-01-15.json) | $5612/10000$ | $-12445/100000$ | $18447/500000$ | 10,197 / 14,241 |
| [(8, 2, 15)](subcell-08-02-15.json) | $5629/10000$ | $-1240/10000$ | $37057/1000000$ | 12,451 / 22,251 |
| [(8, 3, 15)](subcell-08-03-15.json) | $5648/10000$ | $-12353/100000$ | $18627/500000$ | 18,857 / 48,017 |
| [(9, 3, 13)](subcell-09-03-13.json) | $5632/10000$ | $-1239/10000$ | $18529/500000$ | 14,635 / 37,455 |
| [(10, 0, 14)](subcell-10-00-14.json) | $69/125$ | $-249/2000$ | $18343/500000$ | 10,181 / 18,293 |
| [(10, 1, 14)](subcell-10-01-14.json) | $553/1000$ | $-1244/10000$ | $36717/1000000$ | 11,237 / 21,505 |
| [(10, 2, 14)](subcell-10-02-14.json) | $111/200$ | $-311/2500$ | $36669/1000000$ | 13,721 / 27,791 |
| [(10, 3, 13)](subcell-10-03-13.json) | $557/1000$ | $-311/2500$ | $36821/1000000$ | 12,007 / 24,807 |
| [(11, 0, 13)](subcell-11-00-13.json) | $2203/4000$ | $-3119/25000$ | $1803/50000$ | 28,533 / 38,791 |

## Fine cells of cube 7

Consider the original cube with lower corner $(0,0,4)/8$. Suppose its closest-foot dot is at most $2911/5000$. The same kernel and pair cap as for cube 8 apply to all outsider pairs. The reference measure in [the cube 7 certificate](portion-07.json), with $s=7/50$, gives $P(g)+sP(h)>1939/100000$ for every outsider. Its squared reference norm satisfies $V<0.017446146$. The squared-norm upper bound is at most $-0.00136727$. Thus every possible packing in cube 7 has closest-foot dot strictly greater than $2911/5000$.

Bisection in the three anchor coordinates turns the dot bound into whole-cell exclusions. At width $1/32$, 18 descendants of cube 7 survive the previous threshold $109/200$ when the pair geometry is checked to depth 12. Ten of these fail the new threshold. A separate [fine-cell certificate](subcell-03-02-16.json) excludes $(3,2,16)/32$. The box geometry gives closest-foot dot at most $74/125$. With the [degree-fourteen kernel for this cutoff](kernel-14-dot592.json), the pair cap is $-6183/50000$, the reference norm is below $0.037748931$ and the outsider potential exceeds $37307/1000000$. The unweighted seven-outsider norm is therefore negative.

The following fine cells use the parent exclusion for closest-foot dot at most $2911/5000$. The geometry of each cell supplies its upper bound. For the interval between these two cutoffs the checker verifies the displayed pair cap and the potential lower bound on each outsider. Individual replays verify the parent certificate before the fine-cell certificate.

| Lower corner in units of $1/32$ | Closest-foot upper bound | Pair cap | Outsider potential floor |
| --- | ---: | ---: | ---: |
| [(0,0,16)](subcell-00-00-16.json) | $60001/100000$ | $-617/5000$ | $37181/1000000$ |
| [(1,0,16)](subcell-01-00-16.json) | $5989/10000$ | $-6173/50000$ | $37113/1000000$ |
| [(1,1,16)](subcell-01-01-16.json) | $5989/10000$ | $-6173/50000$ | $9353/250000$ |
| [(2,0,16)](subcell-02-00-16.json) | $1191/2000$ | $-12357/100000$ | $18523/500000$ |
| [(2,1,16)](subcell-02-01-16.json) | $1191/2000$ | $-12357/100000$ | $37113/1000000$ |
| [(3,0,16)](subcell-03-00-16.json) | $74/125$ | $-6183/50000$ | $297/8000$ |
| [(3,1,16)](subcell-03-01-16.json) | $74/125$ | $-6183/50000$ | $4641/125000$ |

All 18 previously retained cells at width $1/32$ are excluded, which closes original cube 7. The [root ledger](../root_ledger.py) reproduces the count. The [extension system](../anchor_instances.py) incorporates the exclusions.

## Exact kernel and potential checks

For cube 9 the root geometry first bounds the closest foot dot by $11051/20000$. Every outsider pair therefore has foot dot at most this value. The checker uses the original Euler-angle half-angle and tilt polynomials and the original native Bernstein cover for the pair cap on this domain. It clears common integer denominators before assembling the tensor products, checks all positive leading minors, and compares both reflected Bernstein arrays entry by entry. The two independent cosine signs require 12,471 and 1,057 boxes. [Rotation proof](../../rotation-kernel/proof.md)

Write $N(q)=w^2+x^2+y^2+z^2$. In the unnormalized spin monomial basis, the row $h$ and column $k$ of $S_l(q)$ are given by the coefficient of $t^h$ in
$$
(w+iz+(-y-ix)t)^{2l-k}(y-ix+(w-iz)t)^k /N(q)^l .
$$
This matrix represents quaternion multiplication. In the orthonormal basis the entry acquires the factor $\sqrt{\binom{2l}{k}/\binom{2l}{h}}$, so every unnormalized entry has magnitude at most $2^l$. The original Fourier formula is the real part of $\sum_{hk} A_{hk} S_l(q)_{hk}$ with real rational $A$, summed over $l$. Translating its argument from $g$ to $t_j^{-1}g$ replaces $A$ by $S_l(t_j^{-1})^{\mathsf T}A$. The checker computes this product exactly with Gaussian integers and a common positive denominator, including the normalization by $F(I)$.

For each reference frame the translated coefficient components are rounded down to multiples of $2^{-66}$ before averaging with the exact normalized weights. The absolute error of the resulting rational potential $\widetilde P$ on every rotation is bounded by
$$
\epsilon=2^{-66}\sum_{l=1}^L 2(2l+1)^2 2^l .
$$
Expanding the spin monomials gives an exact homogeneous numerator of degree $2L$ over $N^L$. Evaluating $\sum_j w_j\widetilde P(t_j)+\epsilon$ bounds $V$ from above. To prove $P>u$ it suffices to prove $N^L(\widetilde P-u-\epsilon)>0$.

## Closed quaternion cover

Quaternion negation and reversal of the represented line let each outsider use one of the two charts $w=1$ or $z=1$, with the other three coordinates in $[-1,1]$. Right multiplication by the half-turn about the reference foot exchanges the coordinate pairs $w,y$ and $x,z$ up to signs. In each chart the checker converts the homogeneous numerator to exact tensor Bernstein coefficients and rounds down to multiples of $2^{-30}$. A positive minimum proves the required lower bound throughout a box.

For quaternion $q=(w,x,y,z)$ set $A=w^2+y^2$ and $B=x^2+z^2$. The foot dot is $(A-B)/(A+B)$. The clearance test uses both the foot chord $4B/(A+B)$ and the division-free inequality
$$
4x^2z^2\ge a^2(x^2+y^2)(w^2+z^2).
$$
The two factors of $x^2/(x^2+y^2)\;z^2/(w^2+z^2)$ are separately monotone. The code uses cross multiplication at the favorable endpoints, retaining zero denominators. It applies the two tests to $q$ and to $\bar h q$ and compares both foot dots with the anchor dot. The anchor uses the weaker rational clearance $76536/100000$ and the certified closest-foot dot interval. Integer interval arithmetic on a $2^{-24}$ grid rounds both endpoints outward. Each midpoint split covers its parent with closed children.

A trilinear minorant can settle descendants faster. The elevated coefficients of the trilinear interpolant through the eight corner coefficients are its values at the tensor grid $i/(2L),j/(2L),k/(2L)$. The checker shifts every corner down by the greatest required downward correction rounded outward. The resulting coefficients minorize the original array on the entire box. Failure of that fast check returns to the full Bernstein field.

Run from the repository root with the standard Python and C++ dependencies. The first command independently verifies the shared closest-foot lower bound after building the native library as described in the parent README. The second compiles its own native checkers unless given their paths.

```sh
python3 research/foot-distance-kernel/check_foot_kernel.py research/foot-distance-kernel/close-545.json 109/200 --native /tmp/cylinder-bernstein.so --symmetry --combine
python3 research/foot-distance-kernel/anchored-moment/replay.py research/foot-distance-kernel/anchored-moment/cube-02.json
python3 research/foot-distance-kernel/anchored-moment/replay.py research/foot-distance-kernel/anchored-moment/cube-04.json
python3 research/foot-distance-kernel/anchored-moment/replay.py research/foot-distance-kernel/anchored-moment/cube-08.json
python3 research/foot-distance-kernel/anchored-moment/replay.py research/foot-distance-kernel/anchored-moment/cube-09.json
python3 research/foot-distance-kernel/anchored-moment/replay.py research/foot-distance-kernel/anchored-moment/portion-07.json
python3 research/foot-distance-kernel/anchored-moment/replay.py research/foot-distance-kernel/anchored-moment/subcell-*-16.json
python3 research/foot-distance-kernel/anchored-moment/replay.py research/foot-distance-kernel/anchored-moment/subcell-*-1[345].json
```
