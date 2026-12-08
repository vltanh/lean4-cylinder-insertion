# Which signs preserve every pair distance?

Let a sequence of generic tangent-line configurations converge to a configuration of positive clearance. Orient the axes to converge, and coorient the members of each limiting parallel group. Suppose every pair distance converges to its own limiting configuration's pair distance. Then, in each parallel group, **all internal pair signs eventually agree at each step**. The common sign may vary with the step. Conversely, either common sign can be prescribed independently for each group, even with all feet fixed, by the [common-twist construction](perturbation.md). Thus if there are $k$ nonsingleton parallel groups, there are precisely $2^k$ distance-preserving completions of the oriented, labeled pair signs.

## Proof allowing the feet to move

Fix a parallel group with common direction $u$. Its distinct limiting feet $p_i$ lie on the unit circle in $u^\perp$. Write the approximating directions, up to positive scale, as $u+x_i$, where $x_i\in u^\perp$ tends to zero. Indices for the sequence are suppressed. If a subsequence has mixed internal signs, pass to a further subsequence where every sign is constant. Let $h=\max_{i,j}|x_i-x_j|>0$. After another subsequence $(x_i-x_1)/h$ converges to $v_i$ for every $i$, with $\max_{i,j}|v_i-v_j|=1$.

For $v_i\ne v_j$, the oriented common normal converges after normalization to the unit vector along $u\times(v_j-v_i)$. Indeed the cross product of the raw directions is
$$
u\times(x_j-x_i)+x_i\times(x_j-x_i),
$$
and the error is at most $|x_i|\,|x_j-x_i|$. The approximating foot differences converge to $p_i-p_j$. Recovery of the entire chord $|p_i-p_j|$ forces equality in Cauchy–Schwarz. Consequently, for $y_i=u\times v_i$, the difference $y_j-y_i$ is parallel to $p_j-p_i$ whenever $y_j\ne y_i$.

All $y_i$ are distinct. If two coincide, choose a third different from them, which exists by the diameter normalization. The two chords from the third foot to the coincident-velocity feet would then be parallel. Three distinct points of a circle cannot be collinear. Write $y_j-y_i=\lambda_{ij}(p_j-p_i)$. For any triple, summing its three differences and using the independence of two of its chords forces all three scale factors to agree. It follows that $y_i=b+\lambda p_i$ throughout the group for a single nonzero $\lambda$. For a group of two this follows from its one difference. Hence every pair has limiting signed distance $-\operatorname{sgn}(\lambda)|p_i-p_j|$ in the convention $(p_i-p_j)\cdot(u_i\times u_j)$. This contradicts mixed internal signs. Signs across different groups stabilize by continuity and positive clearance.

## Fixed feet and tight chords

For two fixed feet $p_i,p_j$ of one parallel group, put $c=p_i\cdot p_j$ and use raw directions $u+a(p_i\times u)$ and $u+b(p_j\times u)$. Write $D$ for their distance after splitting, $L=2(1-c)$ for the original squared chord, and
$$
H=a^2+b^2-2cab+(1-c^2)a^2b^2.
$$
The squared cross-product length is $H$, and its dot product with $p_i-p_j$ is $-(1-c)(a+b)$. Hence $D^2=(1-c)^2(a+b)^2/H$ when $H>0$. Expansion gives the exact loss
$$
H(L-D^2)=(1-c^2)\big[(a-b)^2+2(1-c)a^2b^2\big].
$$
For $-1<c<1$, one has $H>0$ whenever $(a,b)\ne(0,0)$, since $H=(a-cb)^2+(1-c^2)(1+a^2)b^2$. The loss is then strictly positive. In geometric terms, retaining the full chord as a minimizing segment requires both directions to be perpendicular to that chord. At either foot its radius and this chord are independent, so the tangent direction is fixed up to sign. This argument applies to arbitrary tangent directions at the two feet, including directions outside the slope chart.

If $b^2\le1$, then $H\le3(a^2+b^2)$: the quadratic part is at most $2(a^2+b^2)$ and the quartic part is at most $a^2$. It follows that
$$
\frac{(a-b)^2}{a^2+b^2}\le\frac{3(L-D^2)}{1-c^2}.
$$
As the pair distance approaches its full chord, the left side tends to zero. Thus both slopes are eventually nonzero and $a/b\to1$. For antipodal feet ($c=-1$) the loss identity instead gives $D=2$ whenever the directions split.

In particular, suppose only that the minimum clearance has lower limit at least $d>0$. In a fixed-foot parallel group join nonantipodal feet whose original chord is exactly $d$. On each such edge its perturbed distance is bounded above by its chord and has lower limit at least $d$, so it converges to $d$. Slopes therefore have ratio tending to one along every path of these edges. In each component with at least two vertices, all slopes eventually have the same sign, and **every pair inside the component** acquires the same oriented pair sign, including pairs whose chords exceed $d$. At an exact fixed-foot clearance $d$, each of the tight edges forces its two axes to retain their original unoriented directions.
