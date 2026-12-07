# Every positive support block needs at least four vertices of degree at least three

In a nine-line maximizing packing with distinct directions and clearance at least the eight-ring threshold, consider any two-connected positive equilibrium block of the type supplied by the [support reduction](../../classification/contact_graphs/affine_equilibrium.md). It has at least **four vertices of supported degree at least three**.

Call these vertices hubs. The [earlier support tests](../shared-contacts/proof.md) give at least three hubs, no adjacent degree-two vertices, and at most one common degree-two neighbor for any two hubs. Replace each pair of supported edges through one degree-two vertex by a single connection between its endpoints. Between any two hubs there are then at most two connections, one direct and one through a degree-two vertex. When both are present, the degree-two vertex turns, because a nonturn puts its two parents at distance $2R$ while a direct contact has distance $R$.

If the block had three hubs, their degrees would sum to at least nine and there would be five or six connections. With six they have multiplicities $(2,2,2)$ on the three hub pairs. This is excluded by the [marked triangle](marked_pairs.md). With five the multiplicities are $(2,2,1)$. Denote the repeated pairs by $AB,AD$, their turning neighbors by $C,E$, and note that $B,D$ are trivalent. The last connection is either a direct contact $BD$, a nonturning degree-two line between $B,D$, or a turning degree-two line between them. The direct case is the [five-axis obstruction](trivalent_wings.md). The other two cases follow below. Additional zero-weight contacts do not affect this enumeration.

## A nonturning middle line

The two parent forces have equal weights and opposite common normals. Axial moment balance on the intervening line forces the two closest points on it to coincide at the midpoint $M$ of the unique shortest segment joining $B,D$. Thus the net torque transmitted between $B,D$ has the same direction as the torque of their direct pair at distance $2R$. The trivalent torque-plane equations at $B,D$ from the five-axis proof still apply.

For clarity, write $p,u$ and $q,v$ for $B,D$, let $k=u\cdot v$, $a=p\cdot v$, $b=q\cdot u$, and $s=\|u\times v\|^2>0$. The midpoint has
$$
 2sM=s(p+q)+(b+ka)u+(a+kb)v .
$$
The middle tangent line passes through $M$, so $\|M\|\ge1$ and its distances from $A,C,E$ force their distances from $M$ to be at least $R$. The outward interval calculations use only division-free versions of these necessary inequalities. Together with the two endpoint torque equations, the replay excludes the whole nonturning case across 32 radius bands, visiting 27,862,403 boxes at maximum depth 21.

## A turning middle line

Let $F$ be this common degree-two neighbor of $B,D$. First construct $(A,B,C)$ with $A$ fixed, as in the [marked pair](marked_pairs.md). The foot $p_F$ is on the sphere and on the radius-$R$ tube about $B$, with direction $u_F$ tangent to the intersection curve. In the local frame of $B$ write $K^2=R(2-R)$, $b^2=2R+R^2+K^2\cos^2\theta$. The entire curve and a tangent vector are
$$
\begin{aligned}
 p_F &= (1-(R^2+K^2\cos^2\theta)/2,\ K\sin\theta\, b/2,\ K\cos\theta),\\
 p'_F &= (K^2\cos\theta\sin\theta,\ K\cos\theta(b-K^2\sin^2\theta/b)/2,\ -K\sin\theta).
\end{aligned}
$$
The derivative never vanishes. This is the [sphere–tube trace](../../classification/contact_graphs/stress.md). At $B$ the three torques are represented by $T_{AB},u_C,u_F$. Their determinant must vanish. Their lengths are irrelevant to this equation. The search also enforces clearance of $F$ to both $A,C$.

Construct $(A,D,E,F')$ independently, using the same conditions at $D$. In an actual realization $F$ and $F'$ have the same unit foot and their direction vectors agree up to sign. These six coordinate comparisons avoid solving for a tangent point symbolically. Impose cross-clearance on all four pairs between $(B,C)$ and $(D,E)$. The outgoing unit normals at the middle foot are proportional to
$$
 n_B=(p_F-p_B)-(p_F\cdot u_B)u_B,
 \qquad n_D=(p_F-p_D)-(p_F\cdot u_D)u_D.
$$
Their positively weighted sum must be radial at $F$. Consequently their scalar products with $u_F\times p_F$ have product at most zero. This additional interval inequality is valid even if an enclosure includes zero.

The replayer starts with 20 intervals per endpoint half-angle and 24 per quarter of the trace. Every surviving interval chain includes a full interval foot and bearing for its copy of $F$. A bitset index uses 20 bins in each coordinate. Intersecting bins form an outer test for agreeing feet and either common bearing sign. The exact interval comparisons and clearance tests follow. Every unexcluded pair is bisected in its widest parameter. Swapping the two arms and applying any common stabilizer of the root preserves the test, so the earlier index can be placed first with its stabilizer fixed.

Run the following from this directory with assertions enabled. Each metric binary optionally accepts one band index from 0 through 31.

```sh
c++ -O3 -std=c++17 trivalent_wings.cpp -o /tmp/cylinder-trivalent-wings
c++ -O3 -std=c++17 turning_wings.cpp -o /tmp/cylinder-turning-wings
/tmp/cylinder-trivalent-wings
/tmp/cylinder-turning-wings
python3 wing_graphs.py --audit /tmp/cylinder-wing-assignments.csv --write-cover /tmp/cylinder-wing-cover.csv
cmp /tmp/cylinder-wing-cover.csv wing_cover.csv
```

All 32 radius bands closed in the turning calculation. Its 357,681,832 boxes reached maximum depth 8, with zero unresolved.

## Resulting exhaustive cover

Among the 732 previous masks considered as exact full graphs, 191 lose every positive-support assignment (22, 144, 22 and 3 graphs with 12 through 15 edges). The three-hub test removes 522 of the previous 2,018 assignments. The 541 old surviving masks and 59 further edge extensions form the regenerated full spanning cover of **600 graphs**. Its counts at 12, 13, 14 and 15 contacts are respectively **133, 407, 57 and 3**. A marked mask can appear within other surviving full graphs when their positive weights use different edges. The strengthened cover accounts for those extensions.

For an independent exact coordinate check, `python3 check_torque_identities.py` constructs 100 rational pairs. Their nearest points give the same common normal, torque factors, and midpoint as the elimination formulas. The closest direction test uses a rational tangent half-angle of $10^{-12}$.
