# Which generic sign classes reach a given packing in the limit?

Let $n\ge3$, let $d>0$, and fix unit tangent frames $(p_i,u_i)$ whose lines have clearance at least $d$. For each oriented pair prescribe a symmetric sign $S_{ij}\in\{-1,1\}$ for $W_{ij}=(p_i-p_j)\cdot(u_i\times u_j)$. A generic configuration has every three directions independent. Call a prescribed pattern *attainable in the limit at* $d$ if there are generic configurations of that sign pattern tending to the given frames whose minimum distances have lower limit at least $d$. Equivalently one can approach the given frames arbitrarily closely with every pair distance greater than $d-\epsilon$, for every $\epsilon>0$.

The following criterion works both with feet held fixed throughout and with feet allowed to converge to the given feet. It uses linear inequalities at the exact value of $d$. The two versions have different choices of variables.

## The endpoint test

An initially nonparallel pair must have its prescribed sign already. Partition the remaining pairs into maximal parallel groups. Within each group coorient the axes along one unit vector $u$, switching the requested signs incident to each reversed axis. Write $P=u^\perp$. For feet held fixed take variables $y_i=a_i p_i$ with one real scalar $a_i$ per line. For feet allowed to move take arbitrary vectors $y_i\in P$.

Start each group with the set $E$ of all its pairs. For $e=ij$ put
$$
 F_e=y_j-y_i,\qquad b_e=S_{ij}(p_i-p_j),\qquad L_e=b_e\cdot F_e.
$$
While $E$ is nonempty, find variables satisfying
$$
 L_e\ge d\|F_e\|\quad(e\in E),\qquad \sum_{e\in E}L_e\ge1. \tag{1}
$$
If infeasible, the test rejects. Otherwise record any solution and remove every edge with $L_e>0$. The test accepts when all edges have been removed. A singleton group needs no tests.

**Theorem.** The prescribed pattern is attainable in the limit at $d$ if and only if the nonparallel signs match and every group accepts, using the variables appropriate to the chosen foot constraint. Any choice of feasible solution in each round works. A group of $m\ge2$ lines needs at most $m-1$ tests, including any final infeasibility test.

Although (1) is written with a norm, it is a linear feasibility problem. Write $\ell_e=\|b_e\|\ge d$ and $Jb_e=u\times b_e$. In the plane $P$, the single edge inequality in (1) is equivalent to
$$
 L_e\ge0,\qquad
 \pm d(Jb_e\cdot F_e)\le\sqrt{\ell_e^2-d^2}\,L_e. \tag{2}
$$
Indeed $\ell_e^2\|F_e\|^2=L_e^2+(Jb_e\cdot F_e)^2$. Keeping $L_e\ge0$ covers the case $\ell_e=d$, when the allowed directions form one closed ray. Algebraic input gives algebraic coefficients.

## Proof

Near a cooriented parallel group each unit direction has a unique *positively rescaled* representative $v_i=u+y_i\times u$, $y_i\in P$. This rescales it to have dot product one with $u$. Tangency to the original foot requires exactly $y_i\in\mathbb R p_i$. Let $h_i=y_i\times u$. For every pair,
$$
 v_i\times v_j=F_e+h_i\times(h_j-h_i),\qquad
 \|h_i\times(h_j-h_i)\|\le\|y_i\|\,\|F_e\|. \tag{3}
$$
In particular the unit common normal differs from $F_e/\|F_e\|$ by a quantity tending uniformly to zero as the directions converge, whenever $F_e\ne0$. The estimate remains valid if one pair splits much more slowly than another. Replacing converging feet by their limits in a unit-normal projection also costs $o(1)$.

**Necessity.** Take any witnessing sequence and any nonempty set $E$ of unresolved edges in this group. Work in the finite-dimensional Euclidean space of the allowed variables. Let $K=\bigcap_{e\in E}\ker F_e$. For each term orthogonally project its variable vector onto $K^\perp$ *within that space*. This preserves every $F_e$ in $E$. The projection is nonzero, since a generic term has distinct unoriented directions on every pair. Divide the projection by its norm and take a convergent subsequence on the unit sphere of $K^\perp$. Its limit $Y$ has $F_e(Y)\ne0$ for at least one edge.

On each such edge the normalized projected difference has the same direction as the original difference. By (3) and convergence of the feet, the signed distance tends along this subsequence to $L_e(Y)/\|F_e(Y)\|$, which is at least $d$. On every other edge the weak inequality at $Y$ is automatic. At least one $L_e(Y)$ is positive. Scaling $Y$ gives (1). This argument applies to every residual set, independently of which feasible vectors earlier rounds selected. Nonparallel signs are necessary by continuity and positive clearance.

**Sufficiency.** Given successive successful choices $Y^1,\ldots,Y^r$ in a group, set $y_i(t)=\sum_{k=1}^r t^kY_i^k$ for $t>0$ and take the directions in (3). On an edge removed in round $k$, its earlier differences vanish by (1) and $d>0$. The first nonzero coefficient of $F_e(t)$ is $F_e(Y^k)$. By (3) its limiting signed distance is therefore $L_e(Y^k)/\|F_e(Y^k)\|\ge d$. The prescribed sign holds for all sufficiently small $t>0$.

Use these curves simultaneously in every group and normalize the directions. With fixed feet tangency already holds. With moving feet normalize the orthogonal projection of each original foot into its new direction's perpendicular plane. This tends to the original foot because the original frame is orthonormal. Nonparallel original pairs keep their signs and limiting distances. For $t$ sufficiently small all pairs are skew and have clearance greater than $d-\epsilon/2$. Holding the current feet fixed, perturb within their tangent planes to make the direction triples independent, preserving all signs and clearance greater than $d-\epsilon$. To see density directly, each triple determinant is multiaffine in local direction slopes and has a nonzero coefficient. The three tangent planes admit independent representatives: distinct feet cannot give three identical planes, and two distinct planes together with any third two-plane admit independent representatives. Thus the finite product of the determinants is a nonzero polynomial. It cannot vanish on an open box. The current feet are distinct for sufficiently small $t$ since their limiting chords are at least $d>0$. Taking the perturbations to zero proves sufficiency.

**Number of tests.** Equal velocity histories define a partition of the group. Its nonsingleton blocks contain exactly the unresolved pairs, since in a successful round $L_e=0$ is equivalent to $F_e=0$ for those pairs. Each successful round splits at least one block. The partition starts with one block and has at most $m$. If a round fails, at least one block is still nonsingleton, so the same bound of $m-1$ includes the failed round.

## One linear test at a strictly smaller clearance

If the given packing has clearance strictly above a prescribed $q>0$, the fixed-feet problem in [sign-completions.md](sign-completions.md) has a simpler test. In each group use one set of scalar variables and impose both signed inequalities in (2) *strictly*, with $q$ in place of $d$. All chords exceed $q$. These two strict inequalities imply $L_e>q\|F_e\|$ and conversely. By homogeneity, all finitely many strict linear slacks may be required to be at least one.

For necessity, take the actual slopes of any sufficiently near fixed-foot witness. Its signed numerator is precisely $L_e$, since the foot difference lies in $P$ and the quadratic cross term in (3) is perpendicular to $P$. The actual normal has norm at least $\|F_e\|$, so strict physical separation implies the strict linear inequalities. For sufficiency scale a solution by a common positive parameter tending to zero and apply (3) and the same generic perturbation as above. This gives one ordinary linear feasibility test per group without guessing slope signs. At the endpoint some of these slacks can vanish.

## Why more than one round can be necessary

Take $d=\sqrt{2-\sqrt2}$, although the example works for every $0<d\le1$. In a plane take unit vectors $p_1,p_2$ with $p_1\cdot p_2=d-1$, and put $p_3=-p_1,\ p_4=-p_2$. Give all four lines the same normal direction to the plane. The minimum original chord is $\sqrt{2d}>d$. Keep the four feet fixed. Prescribe positive $W_{12}$ and negative $W$ on the other five pairs.

For slopes $a_i$ the numerator on a pair is $-(1-c_{ij})(a_i+a_j)$, where $c_{ij}=p_i\cdot p_j$. The slopes $a_1=a_2=-t^2$, $a_3=a_4=t$ give the prescribed signs. The distances on pairs 12 and 34 tend to their chords. Pairs 13 and 24 have antipodal feet and distance two. On 14 and 23 we have $c_{ij}=1-d$, and their distances tend to $1-c_{ij}=d$. A further fixed-foot perturbation ensures generic triples at any strict relaxation.

Nevertheless a single coefficient vector cannot resolve every pair at level $d$. On 14 and 23, squaring $L_e\ge d\|F_e\|$ gives $2(1+c_{ij})a_i a_j\ge0$. The sums on both edges must be positive, so both $a_1$ and $a_2$ must be nonnegative. Pair 12 requires their sum to be negative. Moreover, the squared norm of the actual common normal is $\|F_e\|^2+\|h_i\times h_j\|^2$ by orthogonality in (3). Hence a nearby actual generic split with all distances at least $d$ would satisfy the same impossible inequalities. This example distinguishes attainment of the endpoint from approach to it even when the original configuration has strict slack.

## Application to the nine-axis decision

An alternative global reduction uses [one strict decision query](exact-decision.md). The criterion here instead determines which sign classes can converge to a particular endpoint packing.

For a fixed canonical sign class, generic witnesses at clearances tending to $d_* = \sqrt{2-\sqrt2}$ exist exactly when some physical nine-axis packing at $d_*$ passes the **moving-feet** endpoint test for a labeling, orientation and possible reflection representing that class. Indeed the nine orthonormal frames lie in a compact space, and one can fix the finite relabeling and signs on a subsequence. For any fixed real line parameters the pair displacement passes to the limit, so the limiting lines still have every distance at least $d_*$, including parallel pairs. The theorem applies in both directions. The converse produces the generic witnesses from the accepted endpoint packing. With prescribed limiting feet but variable feet along the sequence one must use the moving-feet version.

For a group of two, either sign is possible even with fixed feet: set both scalar slopes to the same nonzero value with the desired sign of its negative. Then the magnitude of the limiting distance is the full chord. Consequently at any endpoint with only singletons and doublets the criterion simplifies to the physical endpoint inequalities and the prescribed signs on the nonparallel pairs. The search over the positions and directions of an unknown packing remains a geometric feasibility problem. In particular these linear tests at a specified packing do not decide the remaining all-skew sign classes.
