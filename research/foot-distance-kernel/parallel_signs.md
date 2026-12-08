# A sign test for narrow parallel pairs

Take any of the remaining multiplicity rows, in which a parallel direction occurs at most twice. Suppose a doublet at clearance $d=\sqrt{2-\sqrt2}$ has feet $p,q$ with $\|p-q\|<2d$. Coorient its lines by $u$. For any outsider with foot $r$ and direction $v$, let $n=(u\times v)/\|u\times v\|$. The two signed distances $(p-r)\cdot n$ and $(q-r)\cdot n$ have absolute values at least $d$. Opposite signs would give $|(p-q)\cdot n|\ge2d$. Consequently these two rows of the sign graph agree at every outsider. This argument uses a strict width cutoff and retains equality in the original clearance.

The [ledger convention](../../checkpoint/closure.md) gives the same negative internal sign to all cooriented doublets. Switching the odd-degree vertices produces the unique Eulerian representative of a labeled switching class. Before that switch the vertices of each narrow doublet have equal degrees, since their outside rows agree. They are switched together or both left alone. Their internal sign persists and their outside rows still agree. A permutation preserves both properties, and a global complement changes every internal sign together.

Thus $k$ narrow doublets require $k$ disjoint pairs of twin vertices, all with the same internal sign, in the Eulerian sign graph. Here twins have identical neighbors outside their own pair. Compute a maximum matching among eligible pairs separately for each of the two internal signs and take the larger result. The table counts the 1,024 sign labels up to reflection.

| Maximum matching size | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sign labels | 354 | 412 | 195 | 52 | 11 |

In the full 1,024-label enumeration only 63 labels permit three narrow doublets, and only 258 permit two. At least two doublets therefore have chord at least $2d$ on 766 labels in the three-doublet row. A closest-foot pair at the target has chord less than one. On any of the 354 labels without twins, that pair necessarily has distinct directions. The other 670 labels can still admit a closest skew pair. These are reductions within the sign cells.

Run **python3 parallel_signs.py** to regenerate the 1,024 representatives and the matching counts. Add **--csv** for one row per label. Use **--open** to intersect these bounds with the current three-doublet ledger.

## A positive angle gap on the 354 labels without twins

The closest feet in a twin-free sign class also have a quantitative lower bound on their direction separation. Let $s\le1/4$ be any certified slope for a cap containing at most two directions. Orient the closest axes $A,B$ to have nonnegative direction dot product. Then $\|u_A-u_B\|>s/8$.

Indeed, suppose the direction difference is at most $s/8$. Both axes then lie in the cap of slope $s$ centered at $u_A$ since $\tan\angle(u_A,u_B)\le 2\|u_A-u_B\|$. Every other axis $J$ lies outside, so $S_A=\|u_A\times u_J\|>3s/4$ and $S_B=\|u_B\times u_J\|>5s/8$. Their consistently oriented unit common normals $n_A,n_B$ satisfy
$$
 S_AS_B\|n_A-n_B\|^2\le\|(u_A-u_B)\times u_J\|^2,
$$
and hence $\|n_A-n_B\|<1/5$. The signed distances from $A,B$ to $J$ then differ by at most
$$
 \|p_A-p_B\| + \|p_B-p_J\|\,\|n_A-n_B\|<1+2/5<2d.
$$
Their signs agree because each absolute signed distance is at least $d$. The two sign rows agree at all seven outsiders. Passing to the Eulerian representative preserves this twin pair by the same parity argument as above. This contradicts the chosen sign label. The [triple cap theorem](../direction-caps/three_cap.md) supplies a positive $s$ valid uniformly over all packings at the threshold.

## Direction gaps from differing crossing signs

Take any two axes whose tangency feet have chord at most one. Orient their directions $u,v$ so that their dot product is nonnegative, and put $\delta=\|u-v\|$. Compare the signs from these two axes to each of the seven other axes, using the intrinsic twist convention on parallel groups. If at least $k$ signs differ, the following lower bounds hold. They also apply to the closest pair of feet.

| Differing signs, at least | Direction cap slope $s$ | Certified bound on $\delta$ |
| ---: | ---: | ---: |
| 1 | $10^{-16}$ | $>1/(5\cdot10^{16})$ |
| 2 | $1/(2\cdot10^9)$ | $>10^{-10}$ |
| 3 | $1/250000$ | $>1/1250000$ |
| 4 | $1/40$ | $>1/200$ |
| 5 | $1/8$ | $>1/40$ |
| 6 | $2/7$ | $>2/35$ |
| 7 | $1/2$ | $>1/10$ |

To see this, suppose $0<s\le 1/2$ and $\delta\le s/5$. Both axes are in the projective cap of slope $s$ about $u$. For a direction $w$ outside this cap, put $\alpha=\|u\times w\|$ and $\beta=\|v\times w\|$. Then $\alpha>s/\sqrt{1+s^2}>8s/9$ and $\beta\ge\alpha-\delta>31s/45$. Their oriented common normals $n=(u\times w)/\alpha$ and $m=(v\times w)/\beta$ satisfy
$$
\alpha\beta\|n-m\|^2
=\|(u-v)\times w\|^2-(\alpha-\beta)^2
\le\delta^2 .
$$
It follows that $\|n-m\|^2<81/1240<(13/50)^2$. Write $p,q,r$ for the feet of the three axes. The signed distances $(p-r)\cdot n$ and $(q-r)\cdot m$ differ by at most $\|p-q\|+\|q-r\|\,\|n-m\|<1+2(13/50)=38/25$. Opposite signs require a difference of at least $2d>38/25$. Every differing sign therefore places another axis in the cap. It would contain at least $k+2$ axes, while the cited occupancy bounds permit at most $k+1$. [Three-axis cap](../direction-caps/three_cap.md) · [Four-axis cap](../direction-caps/four_cap.md) · [Five-axis cap](../direction-caps/five_cap.md) · [Larger caps](../direction-caps/README.md)

For a labeled pair, let $m$ count its differing signs in the recorded sign graph. Switching one of the pair exchanges $m$ and $7-m$. Switching any other axis, or reflecting the graph, preserves $m$. Thus $\min(m,7-m)$ gives a lower bound for the cooriented count. Among the 36,864 pairs in the 1,024 canonical labels, 18,560 have this lower bound equal to three, and another 12,190 have it equal to two. In 31 labels every pair has at least two differing signs under either coorientation, so every pair with chord at most one satisfies $\delta>10^{-10}$. The verifier prints these labels and checks the rational constants. [Enumeration](parallel_signs.py)

```sh
python3 research/foot-distance-kernel/parallel_signs.py --row-distance
```
