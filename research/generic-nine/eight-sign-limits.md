# Eight-axis restrictions of classes 368 and 874

## Class 874

For every $0<s<d_*=2\sin(\pi/8)$, each eight-label pair-sign restriction of class 874 has a generic tangent-axis realization with minimum distance greater than $s$. Its nine-label representative has exactly the three negative edges among $6,7,8$. Deleting a marked label gives one negative pair. PR #4 constructs a family for that case, including its determinant order. The other six deletions leave a negative triangle. [PR #4 construction](https://github.com/vltanh/lean4-cylinder-insertion/blob/08197a02ce7462d86fb8f9ef2cba13d53373a5cc/research/skew874-subsets/README.md)

For the negative triangle, let $p_k=(\cos\theta_k,\sin\theta_k,0)$ with $\theta_k=\pi/8+k\pi/4$, $0\le k<8$. Mark $0,1,2$. Write $U=\{0,1,2,3\}$ and $B=\{4,5,6,7\}$. Start all directions at $u=e_z$. Choose horizontal vectors
$$
y_k(t)=t a_k+t^2 b_k+t^3 c_k,
$$
with $a_k=0$ on $U$ and $a_k=e_y$ on $B$. Set $b_3=(e_x+e_y)/\sqrt2$ and $b_k=0$ otherwise. Set $c_k=p_k$ on the marked triangle, $c_3=0$, and $c_k=-p_k$ on $B$.

Use direction $u+y_k(t)\times u$, normalized, and normalize the orthogonal projection of $p_k$ to its perpendicular plane for the foot. If $F$ is the first nonzero coefficient of $y_j(t)-y_i(t)$, the unit common normal tends to $F/\|F\|$ because the horizontal part of their cross product before normalization is $y_j-y_i$. Its vertical part is proportional to $y_i\times(y_j-y_i)$ and has higher order in $t$. The limiting signed distance is $(p_i-p_j)\cdot F/\|F\|$. Put $h=\sin(\pi/8)$.

- For $i\in U$ and $j\in B$, $F=e_y$. The upper and lower foot heights are at least $h$ and at most $-h$, so the limit is at least $2h$.
- For marked $i$ and $j=3$, $F=b_3$. The projections of $p_0,p_1,p_2,p_3$ on $b_3$ are $\cos(\pi/8),\cos(\pi/8),h,-h$. The limit is at least $2h$.
- For two marked labels $F=p_j-p_i$, giving $-\|p_i-p_j\|$. For two labels of $B$, $F=p_i-p_j$, giving $+\|p_i-p_j\|$. Every chord has length at least $2h$.

Each of the 28 pairs has a nonzero limiting signed distance. All pairs are thus skew for small $t>0$, with the required signs, and the limiting minimum distance is exactly $d_*$. At any fixed smaller $s$, a sufficiently small generic direction perturbation preserves the signs and the strict clearance. The determinant order of this negative-triangle construction is unrestricted. The [cap theorem for the all-positive determinant order](https://github.com/vltanh/lean4-cylinder-insertion/blob/08197a02ce7462d86fb8f9ef2cba13d53373a5cc/research/skew874-subsets/projective_gap_cap.md) still applies to the order it specifies. The eight-axis realizations may depend on which label was deleted.


## Matchings and class 368

The same octagon realizes a limiting negative graph consisting of any matching on eight vertices. Relabel so that the negative edges are a subset of $01,23,45,67$. Keep the first coefficients $a_k$ from the preceding construction. For the second coefficient take $b_k=0$ when the foot has positive $x$ coordinate and $b_k=e_x$ when it has negative $x$ coordinate. Each upper or lower quadruple is thereby split into its two consecutive pairs. Within a quadruple, the signed limit for two labels in different pairs is the difference of the right and left foot coordinates, at least $2\sin(\pi/8)$. The first-order comparison already proves the bound for labels in different quadruples.

For the two endpoints of a desired negative pair set $c_k=p_k$. For each other pair set $c_k=-p_k$ at both ends. The third-order comparison on that pair gives exactly the negative or positive foot chord, respectively. All eight feet and all degree-one and degree-two splits are fixed independently of the chosen matching. The limit and strict perturbation arguments above apply for every $s<d_*$.

Class 368 has catalogue mask $17111710720$. Reversing the directions with labels $0,1,2,3,4$ leaves exactly the two negative edges $58,67$. Each eight-label deletion therefore leaves a matching. Thus in both classes 368 and 874, every eight-label pair-sign restriction occurs in a generic eight-line packing above each fixed smaller threshold. This still leaves the simultaneous nine-line problem open.
