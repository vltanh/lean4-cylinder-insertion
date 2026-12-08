# A larger excluded band for eight directions

Let nine unit tangent lines have clearance $c\ge 7653/10000$. For every unit vector $z$, at most seven of their directions satisfy
$$
 |u_i\cdot z|\le 10^{-8}.
$$
The ninth direction is unrestricted.

## Flattening with a squared-chord estimate

Use the [horizontal projection and clustering construction](explicit-gap.md#quantitative-flattening-near-a-direction-plane) with band width $e$, projective chord threshold $t$, and $N$ directions. Write $H_i=p_i\cdot z$, let $h_i$ be the horizontal unit direction, and denote the final points on the common vertical unit circle by $P_i$. We use the following three estimates.

1. The rotation sending $u_i$ to $h_i$ moves the foot by at most $\sqrt2 e$. Every subsequent rotation is about $z$, so $|P_i\cdot z-H_i|\le\sqrt2e$.
2. In a common cluster, orient all horizontal directions consistently along a path from a representative. In the applications below $(N-1)t<1/2$, so the lifts close to the representative agree on the short orientation of every cluster edge. Any two lifted directions then have chord at most $(N-1)t$, by a simple connecting path. After the initial rotation, the two feet have distance at least $c-2\sqrt2 e$. Write them as $H_i' z+b_i(z\times h_i)$, $H_j'z+b_j(z\times h_j)$, with $|b_i|,|b_j|\le1$. Aligning their directions to a common horizontal direction changes their squared distance by $-2b_ib_j(1-h_i\cdot h_j)$. Thus
   $$
      |P_i-P_j|^2\ge(c-2\sqrt2 e)^2-((N-1)t)^2 .
   $$
3. For any pair let $b=\min(|h_i-h_j|,|h_i+h_j|)$. If $b>0$, the horizontal angle has sine at least $b/\sqrt2$. The positive-vertical unit common normal differs from $z$ by at most $4e/b$, by the [cross-product estimate](explicit-gap.md#quantitative-flattening-near-a-direction-plane). Hence
   $$
     c\le |H_i-H_j|+8e/b .
   $$
   Different clusters have $b>t$, so their flattened chords are at least $c-8e/t-2\sqrt2 e$.

First take $N=9$, $e=1/5000$, $t=0.032$. The estimates show all nine flattened chords exceed $0.7$. Indeed $(0.7653-3e)^2-(8t)^2>0.7^2$ and $0.7653-8e/t-3e>0.7$. But nine circle points have a chord at most $2\sin(\pi/9)<2\pi/9<0.7$. Thus no plane contains all nine directions in its $1/5000$ band.

## Two possible changes of direction around the octagon

Suppose eight lines satisfy the proposed band, now using $e=10^{-8}$ and $t=0.0003$. Every flattened chord exceeds $0.765$, since $(0.7653-3e)^2-(7t)^2>0.765^2$ and $0.7653-8e/t-3e>0.765$. In particular each exceeds $d_*-1/2000$. In cyclic order the positive angular gaps consequently belong to $[\pi/4-0.001,\,\pi/4+0.007]$, and neighboring chords have length below $0.773$. These bounds follow by the mean value theorem and the gap sum $2\pi$, as in the [stable octagon lemma](explicit-gap.md#a-stable-planar-octagon-lemma).

Mark an edge when its flattened feet differ in height by at least $0.76$. Write $m$ for the angular midpoint of its short arc, measured from the positive horizontal. Its absolute height difference is its chord length times $|\cos m|$. A marked midpoint is within $0.2$ radians of $\pi\mathbb Z$, since $0.76/0.773>\cos(0.2)$. Successive midpoints differ by $\pi/4$ with error at most $0.007$. If two marks are $k$ edges apart, $1\le k\le7$, then $k\pi/4$ is within $0.4+7(0.007)<\pi/4$ of $\pi\mathbb Z$. Hence $k=4$.

If there is at most one marked edge, seven consecutive unmarked edges connect all eight vertices. On each, $|H_i-H_j|<0.76+3e$. Estimate 3 gives projective chord $b<1.6\cdot10^{-5}$, including $b=0$. Thus every one of the eight original directions, up to sign, lies within $7(1.6\cdot10^{-5})+\sqrt2e<1/5000$ of the first horizontal direction. A plane containing it and the ninth direction contradicts the nine-direction assertion.

If two edges are marked, choose the marked midpoint nearest the positive horizontal ray as the starting point. The other is within $0.2$ of the negative horizontal ray, because their angular difference is within $0.028$ of $\pi$. Each unmarked midpoint has distance greater than $\pi/4-0.2-7(0.007)>0.53$ from $\pi\mathbb Z$, so its original height difference is at most $0.773\cos(0.53)+3e<0.68$. The simple estimates for cosine here follow from $\cos x\le1-x^2/2+x^4/24$. Estimate 3 gives $b<10^{-6}$ on each unmarked edge.

The two marks divide the vertices into upper and lower four-vertex chains. Their actual angles are within $0.2+0.0035+7(0.007)<0.253$ of $\pi/8+j\pi/4$ for $j=0,\ldots,7$. Every point of the corresponding upper or lower unit semicircle is therefore within Euclidean distance $\pi/8+0.253<0.65$ of some chain vertex. Convexity gives the same distance bound from each half-disk to the convex hull of its chain.

## The ninth line

The three short direction steps in each chain belong to a single initial cluster, since $10^{-6}<t$. Choose the horizontal direction $w$ of its first vertex. After coorientation the four original directions differ from $w$ by at most $3\cdot10^{-6}+\sqrt2e<3.1\cdot10^{-6}$. Undo the same final azimuth rotation for all four flattened feet so their circle is in $w^\perp$. These rounded feet also differ from their original feet by less than $3.1\cdot10^{-6}$. Indeed, after the initial rotation of size at most $\sqrt2e$, the net azimuthal rotation for foot $i$ takes $h_i$ to $w$ with chord at most $3\cdot10^{-6}$. The upper or lower half-disk estimate is preserved.

The ninth direction $v$ has $|v\cdot z|>1/5000$ by the nine-direction assertion. Thus $|w\times v|>1/5000$. Normalizing the original and rounded cross products changes their unit common normal by at most $2(3.1\cdot10^{-6})/(1/5000)$. The distance change for each outsider pair is at most
$$
  3.1\cdot10^{-6}+4(3.1\cdot10^{-6})/(1/5000)<0.063 .
$$
Every rounded foot is therefore at distance greater than $0.70$ from the outsider's projection line in the chain plane. Consecutive feet have chord less than $0.773$, so they all lie on the same side of this line. Their convex hull also has distance greater than $0.70$ from it. Select the upper or lower chain according to the sign of the outsider foot's height. Its projected foot lies on the projection line in that chain's closed half-disk, hence within $0.65$ of the hull. This contradiction proves the band exclusion.

The complementary [near-parallel exclusion](near-parallel.md) bounds the separation of a pair in every eight-axis subset. The [boundary-cycle theorem](boundary-cycles.md) combines these estimates. The [arithmetic replay](check_strengthened_gap.py) verifies the rational comparisons.
