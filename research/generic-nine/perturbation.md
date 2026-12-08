# Approximating tangent-line packings by generic configurations

Let $L_i=p_i+\mathbb R u_i$, where $|p_i|=|u_i|=1$ and $p_i\cdot u_i=0$. The foot $p_i$ is the unique point of the line on the unit sphere. For $n\ge3$ a configuration is **generic** when every three direction vectors are linearly independent. This condition implies that every pair of directions is distinct up to sign. Write $d_{ij}$ for line distance and $d=\min_{i<j}d_{ij}$.

**Fixed-feet approximation theorem.** Suppose $d>0$. For every $0<\epsilon<d$, the directions can be perturbed arbitrarily little with all feet fixed so that the resulting configuration is generic and every pairwise distance changes by less than $\epsilon$. The signs of all initially nonparallel pairs can be preserved. For each initially parallel group, either sign can be prescribed for all of its internal pairs after coorienting that group. These choices are independent across groups.

The roadmap gives the common-twist limiting argument. PR #4 already uses independent twist senses to exclude parallel-group placements. Here the generic perturbation also keeps every foot fixed, with explicit error bounds and a finite direction-selection algorithm. The statement applies for every finite $n\ge3$. [Roadmap](../../ROADMAP.md) · [Earlier independent twists](https://github.com/vltanh/lean4-cylinder-insertion/blob/0e2102ea40989e9ce89d14b08e111bbc1d61c83b/classification/homogeneous/proof.md)

## Simultaneously splitting the parallel groups

Coorient each parallel group. Write $w_i=p_i\times u_i$. For each group choose a sign $e\in\{-1,1\}$, shared by its members, and let
$$
 V_i=u_i+e_i t w_i,\qquad t>0.
$$
Directions below may be used without normalization, since line distances are invariant under nonzero rescaling of a direction. If $u_i=u_j=u$ and $\ell=|p_i-p_j|$, direct expansion gives
$$
 V_i\times V_j=e_i t(p_j-p_i)+t^2\big(u\cdot(p_i\times p_j)\big)u,
 \qquad (p_i-p_j)\cdot(V_i\times V_j)=-e_i t\ell^2.
$$
Thus these directions are nonparallel for every $t>0$, including the antipodal case. The two terms in the cross product are perpendicular. Since $\big(u\cdot(p_i\times p_j)\big)^2=\ell^2(1-\ell^2/4)$, the line distance is exactly
$$
 d_{ij}(t)=\frac{\ell}{\sqrt{1+t^2(1-\ell^2/4)}}.
$$
In particular its loss from $\ell$ is at most $t^2$, using $\ell\le2$ and $1-(1+x)^{-1/2}\le x/2$ for $x\ge0$.

Let $\sigma$ be the least $|u_i\times u_j|$ among the initially nonparallel pairs, taking $\sigma=1$ if there are none. For such a pair the cross product changes by at most $2t+t^2$. For nonzero vectors $A,B$ one has
$$
 \left|\frac{B}{|B|}-\frac{A}{|A|}\right|\le \frac{2|B-A|}{|A|}.
$$
The signed common-normal projection of $p_i-p_j$ therefore changes by at most $4(2t+t^2)/\sigma$, provided the new cross product is nonzero. Choose a rational
$$
 0<t<\min\{1/4,\ \sigma/8,\ \sigma\epsilon/40,\ \sqrt{\epsilon/4}\}.
$$
Every initially skew pair then changes distance by less than $\epsilon/4$. The same bound holds for the initially parallel pairs. The cross products of all the new raw directions have magnitude at least
$$
 \mu=\min(\sigma/2,t d)>0.
$$

## A finite choice that makes every direction triple independent

Put $W_i(s_i)=u_i+s_i w_i$ and vary $s_i$ in a small interval about $e_i t$. Choose
$$
 0<\rho<\min\{1/4,\mu/6,\mu\epsilon/48\}.
$$
When $|s_i-e_it|\le\rho$, every raw cross product changes by at most $2(1+t)\rho+\rho^2<3\rho$. It remains nonzero, and the signed common-normal projection changes by less than $12\rho/\mu<\epsilon/4$. The bounds apply along the entire interpolation from $e_i t$ to $s_i$, preserving the signs obtained in the first step.

For each triple $i,j,k$ form the multiaffine polynomial
$$
 P_{ijk}(s_i,s_j,s_k)=\det(W_i(s_i),W_j(s_j),W_k(s_k)).
$$
It is nonzero as a polynomial. The bases $(u_i,w_i)$ span the planes $p_i^\perp$. If all three planes coincided, the three feet would be among the same two antipodal points. Repeated feet are impossible at positive clearance. To see the independent representatives explicitly, relabel the triple so $p_i^\perp\ne p_k^\perp$. Choose a vector in the first plane outside the third and a vector in the second plane independent of it. Their span differs from the third plane, which thus supplies a third independent vector. Multilinearity in the three plane bases now gives a nonzero coefficient of $P_{ijk}$.

The product of these polynomials over all triples is nonzero and has degree at most $\binom{n-1}{2}$ in each scalar variable. A polynomial with degree at most $b$ in each variable that vanishes on a product of $b+1$ distinct values per variable is identically zero, by successive univariate interpolation. Consequently one may choose **any** $\binom{n-1}{2}+1$ distinct rationals in each prescribed interval. Some tuple makes all triples independent. For nine axes this gives **29 choices per axis**. This is a finite existence argument. It requires no enumeration of that Cartesian product to apply the reduction.

For nine axes the options can even be selected greedily in at most $9\cdot29$ candidate trials. Process axes in any order. At step $i$, require the new direction to avoid every later plane $p_r^\perp$ different from its own. Each such plane forbids at most one choice of $s_i$. At $i=2$ also avoid the first direction. From $i=3$ onward avoid the plane spanned by each pair of earlier directions. None of these pair spans can equal $p_i^\perp$. Indeed, an earlier direction can lie in that plane only if its own plane equals $p_i^\perp$, by the future-plane requirement. There is at most one other foot in $\{p_i,-p_i\}$. The earlier directions are pairwise independent by construction. Thus each earlier pair also forbids at most one candidate. At steps one and two at most eight values are forbidden. At step $3\le i\le9$ the total is at most $9-i+\binom{i-1}{2}\le28$. At every step at least one of the 29 candidates remains, and all resulting triples are independent. This selection uses linear forbidden conditions in the scalar being chosen.

Taking $t$ and then $\rho$ arbitrarily small proves the approximation and the sign assertions. This proof also works if the feet satisfy additional restrictions, since every foot stays fixed.

## A single parameter also suffices

Number the axes from $0$ to $n-1$ and set $s_i(t)=e_i t+t^{n+1+i}$. For a fixed triple, every monomial of its multiaffine determinant has a distinct highest degree after this substitution. Indeed the eight subset sums of the three distinct integers $n+1+i,n+1+j,n+1+k$ are distinct. Every singleton is smaller than every pair sum, the three pair sums differ, and the full sum exceeds each pair sum. Thus the highest degree contributed by a nonzero coefficient cannot cancel. Each triple determinant is a nonzero univariate polynomial. All sufficiently small positive $t$ avoid their finitely many roots. The higher-order terms are $o(t)$, so the common-twist distance estimates and pair signs persist, including for parallel pairs whose cross product has order $t$. This gives a single explicit fixed-feet curve with every sufficiently small positive parameter generic.

The [endpoint sign theorem](endpoint-completions.md) gives a necessary and sufficient criterion for approaching the exact input clearance within a prescribed class. The [rigidity theorem](distance-rigidity.md) determines all sign completions that recover every individual pair distance.

## Consequences for insertion

1. Let $D_n$ be the supremum clearance over all tangent-line packings. It is also the supremum over generic packings with rational orthonormal frames. After the fixed-feet perturbation, every cross product and every direction determinant is nonzero. Both properties and the strict relaxed clearance survive a sufficiently small perturbation of the frames. Rational frames are dense: for a rotation quaternion, approximate its four entries by rationals and divide the quadratic rotation matrix by the squared quaternion norm. This last rationalization may move the feet. Together with the reverse inclusion it proves equality of suprema.
2. At $d_8=\sqrt{2-\sqrt2}$, a nine-line packing would yield a generic one with all distances strictly greater than $153/200$. The strict slack is exact, since $56591^2>2\cdot40000^2$ and hence $2-(153/200)^2>\sqrt2$. Excluding every generic sign class at $153/200$ thus disproves insertion. An exclusion with a uniform class bound strictly below $d_8$ also suffices, even when different classes have different bounds. There are only finitely many classes. The [explicit gap](explicit-gap.md) discharges six at one common rational threshold.
3. If the hypothetical packing has $k$ parallel pairs as its only nontrivial parallel groups, it produces all $2^k$ sign completions at every strict relaxation. These are completions before taking switching, reflection and relabeling quotients. Several can have the same canonical label. An exclusion of **any one** realizable completion at a strictly smaller threshold rules out that starting configuration. To close an entire catalogue cell, the exclusion must cover every admissible placement of its parallel groups.

### Why the threshold loss matters

The distinction between pointwise strictness and a strict bound on a supremum occurs already for three lines. Their minimum distance is at most $\sqrt3$, since
$$
 \sum_{i<j}|p_i-p_j|^2=9-|p_1+p_2+p_3|^2\le9.
$$
If the line distances are all at least $\sqrt3$, all three chords have length $\sqrt3$. Each chord is then a shortest segment between its two lines, so it is perpendicular to both directions. At every foot the two chords are independent and span the equilateral triangle's plane. All three lines are therefore parallel to its normal. Conversely these parallel lines attain $\sqrt3$. Every generic triple has clearance strictly below $\sqrt3$, while the theorem gives generic triples approaching it arbitrarily closely. The fixed-threshold supremum issue is therefore substantive.

## Exact reconstruction on rational input

The companion `genericize.py` takes unit rational tangent frames, a positive rational distance tolerance, and a choice of twist sign for each parallel group. Its half-angle parameterization gives rational unit outputs and keeps the supplied feet. For rational $h$, replace $u$ by
$$
 ((1-h^2)u+2h(p\times u))/(1+h^2).
$$
At step size $a=1/16,1/32,\ldots$, try candidate half-angles $h=e_i a+(j/M)a^2$, $0\le j<M$, where $M=1+\max(n-1,\binom{n-1}{2})$. The corresponding slopes $2h/(1-h^2)$ are distinct in this interval. The greedy construction above picks admissible candidates at each step. Uniformly over candidates the slopes equal $2e_i a/(1-a^2)+O(a^2)$. The initial parallel-group cross products have magnitude at least a fixed positive multiple of $a$, while the independent changes have size $O(a^2)$. Hence every distance converges and the chosen signs stabilize. Halving terminates. The script checks every achieved distance change exactly by comparing squared distances and verifies all output triple determinants.

From this directory run `python3 genericize.py example.json --epsilon 1/1000000`. The example contains nine axes in two parallel groups, antipodal feet, opposite input orientations and independent twist senses. It exercises the perturbation theorem at its own positive clearance.

A second input, `octagon.json`, gives a sharp check on local sign obstructions. It consists of eight vertical axes with equatorial feet at the four quarter-turn images of $(1,0)$ and $(4059,4060)/5741$. Its minimum squared clearance is $3362/5741>(153/200+1/100000)^2$. Perturb the input with all positive twist senses and tolerance $1/100000$. The output is a generic rational eight-axis packing of clearance strictly greater than $153/200$ with all 28 signed products negative. In particular the homogeneous signed pattern on any eight vertices has a strict realization at the relaxed threshold. An exclusion of the homogeneous nine-vertex class based solely on forbidding an induced sign pattern on at most eight vertices cannot work. Extension tests can still use the actual locations and directions of the eight lines.

[Nonuniform twists and the short-chord criterion](nonuniform.md) give additional sign choices when a parallel group has widely separated feet.
