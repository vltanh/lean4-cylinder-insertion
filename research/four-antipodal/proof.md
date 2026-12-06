# Four antipodal pairs and the antipodal-conflict graph

Four pairs of sphere-tangent lines of the form $L_i,-L_i$, in four distinct directions, cannot have mutual clearance $3/4$. All conclusions below include equality in the original packing's threshold.

* In any packing at clearance at least $3/4$, every four lines of distinct directions contain two with $\operatorname{dist}(L_i,-L_j)<3/4$. Otherwise those four and their antipodes give the forbidden eight lines. Thus, for nine distinct directions, the graph with these strict conflicts as edges has independence number at most three and at least nine edges, by Turán's theorem applied to the complement.
* Three antipodal doublets in three distinct directions at this clearance admit no seventh line in a fourth direction. Moreover suppose three doublets with feet $p_i,p_i'$ satisfy $\|p_i+p_i'\|\le\epsilon$ and all seven lines, including one outsider in a fourth direction, meet clearance $3/4+\epsilon$. Keep one line of each doublet and the outsider. Each of their six inverted pair distances is at least $3/4$, since one can replace an omitted mate by its partner's antipode at a cost of at most $\epsilon$. This too is impossible.
* If a nine-line packing has two exact antipodal doublets and five singletons in distinct further directions, every two singleton lines have an antipodal conflict. Pair them with one representative from each doublet to apply the four-line condition.

## Four tournaments

Choose one line from each antipodal pair. For distinct directions $u_i,u_j$ use the canonical common unit normal $n=(u_i\times u_j)/\|u_i\times u_j\|$. If the signed projections of the two selected feet on $n$ are $x,y$, their original and inverted distances are $|x-y|$ and $|x+y|$. The smaller equals $\big||x|-|y|\big|$. Direct the edge toward the larger absolute projection, which exceeds the smaller by at least $3/4$.

Use the lexicographic ordering of the six pairs on labels $0,1,2,3$. A bit one means the smaller label has the larger projection. Enumerating the 64 words modulo all 24 label permutations gives masks $0,2,4,5$. A triple of coplanar directions is impossible because its three absolute projections on their shared normal would be three points of $[0,1]$ with pairwise differences at least $3/4$.

## The four-direction circuit for masks 2 and 4

There is a dependence $\sum_i c_i u_i=0$ with all $c_i\ne0$. Write $p_i$ for the unit foot, $m_i=p_i\times u_i$ and
$$w_{ij}=|c_ic_j|\|u_i\times u_j\|,\qquad B_{ij}=|c_ic_j|\,|m_i\cdot u_j|,\qquad C_{ij}=|c_ic_j|\,|p_i\cdot u_j|.$$
Normalize all three arrays by the common positive factor making $\sum_{i<j}w_{ij}=1$. At every vertex, the largest of its three $B$ values is the sum of the other two. Indeed the signed version of their row sums to zero by the direction dependence. The same holds for $C$. Orthogonality of $p_i,m_i,u_i$ gives $B_{ij}^2+C_{ij}^2=w_{ij}^2$. The absolute foot projection on the common normal is $B_{ij}/w_{ij}$, so a win for $i$ requires $B_{ij}-B_{ji}\ge3w_{ij}/4$.

To check this small system it suffices to enclose the quarter circle by a union of rational polygons. The points at parameters $t=0,1/3,2/3,1$ have coordinates $((1-t^2)/(1+t^2),2t/(1+t^2))$. For every $t$, its scalar product with $(B,C)$ is at most $w$. On at least one interval with consecutive endpoints $u,v$, the arc lies beyond its chord, giving $(1-uv)B+(u+v)C\ge(1+uv)w$. These linear inclusions include all arc endpoints. The exact rational linear-arithmetic checker rules out masks 2 and 4. Run `python3 check_circuits.py`. It also regenerates all four tournament classes.

## Rotation kernels for masks 0 and 5

Use the positive rotation kernels and the Euler convention derived in [the two-point proof](../rotation-kernel/proof.md). In its reference frame the foot is the y-axis and the direction the z-axis. For $R_i^{-1}R_j=R_z(\alpha)R_y(\beta)R_z(\gamma)$, the two foot projections on the canonical common normal are $x=\cos\alpha$ and $y=\cos\gamma$. This follows by rotating the reference normal $(-\sin\alpha,\cos\alpha,0)$ back through $R_z(\alpha)$ and $R_y(\beta)$. The sign of $|x|-|y|$ is fixed on each labeled edge by the tournament.

In each degree $l$ the integer coefficient matrix now has four label blocks. The modes in each label block use even indices, the real cosine basis in even degree and sine basis in odd degree. Each coefficient matrix is scaled in those coordinates by the same positive diagonal factors and $10^{-6}$ as in the two-point proof. Its leading principal minors are positive. If $D_l$ denotes the rotation representation, the block matrix $D_l(R_i^{-1}R_j)$ on labels and modes is a Gram matrix. Pairing it with the positive coefficient matrix gives a nonnegative total. The four diagonal contributions sum to the total trace $T$. Each off-diagonal pair of blocks contributes $2\operatorname{tr}(M_{ij}^{\mathsf T}D_l(R_i^{-1}R_j))$ in the real basis, with the representation restricted to the chosen modes.

For every edge the checker constructs its full doubled off-diagonal polynomial expression $P+\sin\alpha\sin\gamma\,Q$. From its rational cap $b$, it checks strict positivity of $H=b-P$ and $J=H^2-(1-x^2)(1-y^2)Q^2$. Both polynomials have even powers of $x$ and $y$ separately. It suffices to check $x,y\in[0,1]$ with the winner's coordinate at least $3/4$ above the loser's. The third variable $z=\cos\beta$ ranges over $[-1,1]$. Each check uses exact Bernstein subdivision with closed children, as in the two-point proof. In each mask the trace plus the six caps is strictly negative, contradicting nonnegativity of the paired Gram matrices. Run `python3 check_kernels.py` to check both integer input files.

## Angular clauses for the insertion ledger

The sign convention for a nonparallel original pair chooses a positive-facing height $h$ and an opposite height $l$ so that $\sin h-\sin l\ge153/200$. A conflict additionally requires $|\sin h+\sin l|<3/4$. Thus $h>0>l$. Writing $A=h$ and $B=-l$, both angles lie in $[0,90]$ degrees. If their absolute difference is $t$, the smallest possible value of $|\sin A-\sin B|$ equals $1-\cos t$ by monotonicity of the sine increments. In particular $t<77$ degrees, since $\cos77^\circ=\sin13^\circ<13\pi/180<1/4$. This proves the necessary height constraints used in [the four-set clause generator](../direction-area/four_conflicts.py). Its disjunction runs over all six pairs for every choice of four distinct direction groups and one foot from each.
