# An explicit clearance gap for every homogeneous eight in nine

The [convex boundary proof](boundary-cycles.md) strengthens the gap below to $8\cdot10^{-11}$ and permits arbitrary signs on the twenty diagonals. The estimates below give the original $10^{-24}$ bound and the flattening construction used in the stronger proof.

Put $d_*=2\sin(\pi/8)=\sqrt{2-\sqrt2}$. Every generic nine-axis configuration containing a homogeneous eight has minimum pair distance strictly below $d_*-10^{-24}$. In particular the five labels 0, 165, 717, 972 and 1023 have suprema at most $d_*-10^{-24}$. The proof uses the [nonconvex-eight certificates](classes.md) and a quantitative version of the eight-coplanar-direction argument in [basic.md](../../classification/geometry/basic.md). The finite arithmetic comparisons can be replayed with `python3 research/generic-nine/check_gap.py`.

## Eight directions cannot be this close to one plane

First consider any nine unit tangent lines of clearance $c\ge7653/10000$, allowing parallel pairs. For every unit $z$ and every subset of eight axes, some direction in that subset satisfies $|u_i\cdot z|>5\cdot10^{-12}$. We prove this geometric claim using the three estimates below.

If all nine have $|u_i\cdot z|\le3\cdot10^{-5}$, flatten them with $N=9$, $e=3\cdot10^{-5}$, $t=0.004$. The resulting nine points on one unit circle have minimum chord greater than $c-0.06409>44/63$. Their shortest circular gap is at most $2\pi/9$, giving a chord at most $2\sin(\pi/9)<44/63$. This excludes the nine-direction band for every choice of plane.

Now suppose the proposed eight have $|u_i\cdot z|\le5\cdot10^{-12}$. Flatten those eight with $t=10^{-7}$. Before the final rotation of each cluster, every rounded foot and cooriented direction is within $8\cdot10^{-7}$ of its original vector. After the cluster rotations, every chord, and every absolute height difference across clusters, is greater than $c-0.000401>d_*-1/2000$. Here $d_*<0.76537$. Label the eight flattened circle points by their clusters. The stable octagon lemma below applies.

If all eight belong to one cluster, choose a plane through its horizontal representative direction and the ninth direction. Every one of the nine directions is within the excluded $3\cdot10^{-5}$ band around this plane. Otherwise there are exactly two clusters of four consecutive feet. Their neighboring chords are shorter than $d_*+14/2000<0.8$. Each rounded cluster, in its own transverse plane, has its corresponding upper or lower unit half-disk within $3/5$ of its convex hull. This follows by undoing that cluster's final rotation, which preserves height. The ninth direction must satisfy $|u_9\cdot z|>3\cdot10^{-5}$ by the nine-direction band exclusion. The projected ninth-axis argument below rules out its distance from these two bundles. This proves the geometric claim.

## From small spherical area to the gap

Suppose now that a generic packing containing a homogeneous eight has clearance $c\ge d_*-10^{-24}>7653/10000$. Orient and, if needed, reflect the eight so all their pair signs are positive. The nonconvex-eight test at $153/200$ forces the eight directions into convex position in an open hemisphere. If $A$ is their spherical polygon area, the [cycle estimate](small-area.md) implies
$$
 A\le 8(d_*-c)/\cos(\pi/8)<9\cdot10^{-24}.
$$
Every determinant on these eight has absolute value at most $2A<18\cdot10^{-24}$ by the tetrahedron-to-sector volume comparison. If any pair has cross-product norm at least $5\cdot10^{-12}$, normalize its cross product to get a unit $z$. Every other direction then has $|u_i\cdot z|<(18\cdot10^{-24})/(5\cdot10^{-12})<5\cdot10^{-12}$. If every pair has smaller cross-product norm, any unit $z$ perpendicular to the first direction gives the same bound. The geometric claim excludes both possibilities.

For a single rational threshold usable in the generic search, set
$$
 s=\frac{765366864730179543456919}{10^{24}} .
$$
Exact integer squaring verifies $d_*-10^{-24}<s<d_*$. At $s$ the five homogeneous-eight classes are excluded by this theorem, and the rook class 46 is excluded already at $153/200$. This discharges six of the 1,024 classes for the reduction. The four nonzero homogeneous-eight labels still have no exclusion here at the lower threshold $153/200$.

## Quantitative flattening near a direction plane

Fix a unit normal $z$. Let $N\in\{8,9\}$ and let $(p_i,u_i)$ be unit tangent frames, with $p_i\cdot u_i=0$, pairwise line distances at least $c$, and $|u_i\cdot z|\le e\le 1/4$. Fix $0<t\le1$ and write $H_i=p_i\cdot z$.

There are clusters $G$, horizontal representative unit directions $v_G$, and unit points $q_i\in v_G^\perp$ for $i\in G$ such that
$$
\|q_i-p_i\|\le L,\qquad |q_i\cdot z-H_i|\le\sqrt2 e,
\qquad L=\sqrt2 e+(N-1)t .
$$
After rotating each cluster rigidly about $z$ to send $v_G$ to one fixed horizontal direction, its $q_i$ become points $P_i$ on the same vertical unit circle. For every pair their chord satisfies
$$
\|P_i-P_j\|\ge c-2\sqrt2 e-
\max\{2(N-1)t,8e/t\}.
$$
In particular, taking $t=\sqrt{e/2}$ when $e>0$ gives loss at most $2\sqrt2 e+8\sqrt{2e}$ for both $N=8$ and $N=9$. For distinct clusters, the stronger height statement
$$
|H_i-H_j|\ge c-8e/t
$$
holds before any frame changes. When $e=0$, take exact parallel classes and apply the same construction with zero loss.

**Construction.** Let $h_i$ be the normalized horizontal projection of $u_i$. Join $i,j$ when the unoriented chord $\min\{\|h_i-h_j\|,\|h_i+h_j\|\}$ is at most $t$. Use the components of this graph. In a component take $v_G$ to be any one of its projected directions. The unoriented chord obeys the triangle inequality, so after reorienting each axis and its projected direction one has $\|h_i-v_G\|\le(N-1)t$. Indeed any simple connecting path has at most $N-1$ edges.

The least-angle rotation sending $u_i$ to $h_i$ moves every unit vector by at most
$$
\|u_i-h_i\|=\sqrt{2(1-\sqrt{1-(u_i\cdot z)^2})}\le\sqrt2 e.
$$
Apply it to $p_i$, then rotate about $z$ to take $h_i$ to $v_G$. This second rotation moves a unit vector by at most $\|h_i-v_G\|$ and preserves its height. The resulting $q_i$ satisfies the two stated error bounds and is unit perpendicular to $v_G$. Rotate each cluster as in the statement to obtain $P_i$.

If $i,j$ belong to the same cluster, the last rotation is common, and
$$
\|P_i-P_j\|=\|q_i-q_j\|\ge\|p_i-p_j\|-2L\ge c-2L.
$$

For distinct clusters let $\theta\in[0,\pi/2]$ be the unoriented angle between $h_i,h_j$. Their unoriented chord is greater than $t$, hence $\sin\theta=2\sin(\theta/2)\cos(\theta/2)>t/\sqrt2$. Write $u_i=s_i h_i+a_i z$, with $s_i=\sqrt{1-a_i^2}$. The magnitude of the vertical component of $u_i\times u_j$ is $s_i s_j\sin\theta>(1-e^2)t/\sqrt2$. Its horizontal component has norm at most $|s_i a_j|+|s_j a_i|\le 2e$.

Choose the unit normal $n$ to the two lines' directions with $n\cdot z>0$. If $\beta$ is its angle to $z$, then
$$
\|n-z\|=2\sin(\beta/2)\le\tan\beta
\le\frac{2\sqrt2 e}{(1-e^2)t}\le4e/t .
$$
Since $\|p_i-p_j\|\le2$, the actual distance between the two lines obeys
$$
c\le |(p_i-p_j)\cdot n|\le |H_i-H_j|+8e/t .
$$
A chord dominates its vertical component, and each final height differs from $H_i$ by at most $\sqrt2 e$. This gives the claimed cross-cluster chord bound and finishes the proof.

## A stable planar octagon lemma

Let eight labeled points on the unit circle have pairwise chord distance at least $d_*-e$, where $d_*=2\sin(\pi/8)$ and $0\le e\le1/2000$. Use cyclic order and fix a vertical coordinate $h$. Suppose that whenever consecutive labels differ, their heights differ by at least $d_*-e$. Either all labels agree, or exactly two labels occur, each on four consecutive vertices. In the latter case the upper and lower four-point sets have convex hulls whose closed $3/5$-neighborhoods contain the upper and lower unit half-disks respectively.

Write $g_i$ for the positive successive angular gaps. When $g_i<\pi/4$, the derivative of $2\sin(g/2)$ on $[g_i,\pi/4]$ exceeds $1/2$. Hence $g_i\ge\pi/4-2e$ in every case. Summing the other seven gaps gives $g_i\le\pi/4+14e$. Because the chord function is 1-Lipschitz, the $i$th chord has length at most $d_*+14e$.

Let $m_i$ be the angular midpoint of this arc, measuring angles from the positive horizontal. The absolute vertical displacement of the chord equals its length times $|\cos m_i|$. At a change of label,
$$
|\cos m_i|\ge (d_*-e)/(d_*+14e)\ge 1-20e,
$$
since $d_*>3/4$. Therefore $m_i$ lies within $3/20$ radian of a multiple of $\pi$. Indeed $1-\cos(3/20)\ge (3/20)^2/2-(3/20)^4/24>20/2000$.

Successive arc midpoints advance by $(g_i+g_{i+1})/2$, within $14e$ of $\pi/4$. If changes occur $k$ edges apart, $1\le k\le7$, then $k\pi/4$ lies within $3/10+98e<\pi/4$ of $\pi\mathbb Z$. Thus $k=4$. A nonconstant cyclic labeling changes at least twice, so its two changes are opposite and its two constant blocks have length four. Their midpoints at the changes are within $3/20$ of opposite horizontal rays, because their unwrapped angles differ by $\pi$ up to $56e$.

Start at the midpoint close to angle zero, and increase the angle counterclockwise. The eight successive vertices have angles within $3/20+7e+7\cdot14e<203/1000$ of $\pi/8+j\pi/4$, $0\le j\le7$, since one half-gap and at most seven full gaps intervene. The first four constitute the upper block, the next four the lower. Every point of each unit semicircle lies within angular distance $\pi/8+203/1000<3/5$ of its nearest corresponding actual vertex. Euclidean chord distance is at most angular distance. The closed $3/5$-neighborhood of each block's convex hull is convex, hence contains the entire half-disk spanned by that semicircle.

## Transferring clearance to a rounded horizontal bundle

Let $z$ be the common vertical unit vector, let the outsider have foot $p$ and unit direction $v$, and suppose $|v\cdot z|\ge3\cdot10^{-5}$. Each of the other eight axes has unit foot and unit direction $(p_i,u_i)$, with distance at least $153/200$ to the outsider. In the rounded configuration let its foot be $q_i$ and its horizontal group direction $w_i$. Coorient $u_i$ so that $|u_i-w_i|<8\cdot10^{-7}$, and suppose $|p_i-q_i|<8\cdot10^{-7}$.

The cross product $C=w_i\times v$ has norm at least $|v\cdot z|$, since $w_i\perp z$. For $D=u_i\times v$, one has $|D-C|<8\cdot10^{-7}$, so both are nonzero and their unit normals differ by at most $2|D-C|/|C|<4/75$. The distance change on replacing the $i$th line with its rounded line is bounded by
$$
|q_i-p_i|+|p_i-p|\,\left|D/|D|-C/|C|\right|
<8\cdot10^{-7}+8/75<0.107.
$$
Every rounded line would therefore have outsider distance greater than $0.658$.

For a bundle with direction $w$, work in its transverse plane $w^\perp$. The orthogonal projection of the outsider is a line $\ell$ because $w\times v\ne0$. Its distance from each rounded foot $q_i$ is exactly the three-dimensional distance of the associated rounded line from the outsider. The orthogonal projection $x$ of $p$ lies on $\ell$, in the closed unit disk, and $z\cdot x=z\cdot p$.

If consecutive feet in a connected chain have chord length $<0.8$, they must be on the same side of $\ell$, since distances $>0.658$ on opposite sides would force their chord to exceed $2(0.658)$. Hence the entire convex hull of that chain has distance $>0.658$ from $\ell$. In the two-bundle case use the upper four-foot chain when $z\cdot p\ge0$ and the lower chain otherwise. The planar estimate puts every point of its corresponding closed half-disk within $0.60$ of the convex hull. Applying it to $x\in\ell$ contradicts the lower bound on distance.
