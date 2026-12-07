# Eliminating a bearing at every two-parent contact

For an all-distinct maximizing representative, the [732 contact graphs](../shared-contacts/proof.md) require at most **13 continuous parameters including the common clearance**. Most require only twelve. The other choices are roots of explicit univariate equations of degree at most four. This reduction covers parallel *limits* through the project's separate parallel strata. Here the constructed directions themselves are distinct.

| Contact edges | Graphs | Two-parent steps | Continuous parameters including the clearance |
| ---: | ---: | ---: | ---: |
| 12 | 155 | 4 | 13 |
| 13 | 511 | 5 | 12 |
| 14 | 62 | 6 | 11 |
| 15 | 4 | 7 | 10 |

At the exact threshold the older 63 bridgeless graphs have respectively 1, 7, 27, 24, 3 and 1 graphs with one through six two-parent steps. Their continuous dimensions are bounded by 15 through 10. To recover every labeled construction, run `python3 three_trees.py
python3 two_parent_orders.py --output orders.json` from this directory. The checker verifies that **every prescribed contact** is included during construction.

## Two contacts cost at most one continuous variable

Fix the parent lines $p+\mathbb Ru$ and $q+\mathbb Rw$. Their directions are distinct. Write $D,E>0$ for the distances prescribed from the new line to each, respectively. In the graph census both equal $R$. Choose the oriented common normal $n\perp u$ to point toward the new line. Let $t=p\cdot n +D$, $h=\sqrt{1-t^2}$. For each direction $v\perp n$ of unit norm the child has foot $p'=tn+h(v\times n)$ and moment $p'\times v=t(n\times v)+hn$. The [tree parameterization](README.md) covers both signs by orienting $v$. Keep $|t|\le1$, $u\times v\ne0$ and $w\times v\ne0$.

Inside the two-dimensional plane perpendicular to $n$, let $b$ be the projection of $w$, let $a$ be the projection of $q\times w+t(w\times n)$, and put $c=h(w\cdot n)$. The squared-distance equation to the second parent becomes
$$
  (c+a\cdot v)^2 = E^2(1-(b\cdot v)^2).
$$
Circle half-angle substitution gives a quartic. Every nonidentically zero instance has at most four projective roots, including any root at the omitted half-angle chart endpoint. Root isolation over algebraic previous parameters and the division-free expression both retain repeated roots.

There is also a complete treatment of identically zero fibers. Subtract the equations at $v$ and $-v$ to get $ca=0$. If $c\ne0$, then $a=0$ and $(b\cdot v)^2$ is constant on the circle. Thus $b=0$ and $w$ is parallel to $n$. But then $a=q\times w$ is a unit vector. If $c=0$, the circle identity is equivalent to $aa^T+E^2bb^T=E^2 I_2$. The two columns $a/E,b$ form an orthogonal matrix, so $\|b\|=1$ and $w\perp n$. Thus $n$ must be one of the two unit common normals of the two parents. At either such normal evaluate the polynomial directly. An identically zero equation leaves the single free bearing $v$; otherwise retain only the polynomial's roots. When $D=E=R$ the exceptional case further requires the anchor distance to be $2R$. Indeed all nonparallel three directions then lie in $n^\perp$, and their heights have pair distances $R$ to the child and strictly positive distance between the parents.

Each one-parent step uses two continuous circle parameters. Each two-parent step uses one circle parameter and finitely many root choices, including the exceptional branch just described. Common rotations fix the first line. Eight steps with $k$ two-parent steps therefore require $16-k$ continuous parameters, plus the clearance when maximizing. All other clearance inequalities and direction multiplicities still apply. This count alone gives no global infeasibility certificate.

## A supported two-valent vertex is finite from its two parents

For a turning vertex its two closest points are its unit foot. It must be a tangency point of the two sphere–tube traces. The degree-eight elimination with root multiplicities in the [support proof](../../classification/contact_graphs/stress.md) bounds the candidates by four, and the regular trace tangent fixes the new axis.

For a nonturning two-valent vertex the three directions lie in a plane $n^\perp$. Their heights are pairwise distinct, and the two parents have heights $H-R$ and $H+R$ about the middle line at $H$. Hence $|H|\le1-R<1$. The two forces on the middle axis point in opposite directions along $n$. Their sum is radial by equilibrium. Its foot cannot be parallel to $n$ since $|H|<1$, so the forces have equal weights. The axial moment equation now forces the two closest points on the middle line to coincide. The two parent endpoints are exactly $2R$ apart along $n$, hence are the endpoints of the unique shortest segment between the two skew parents. The middle line must pass through its midpoint in the plane of height $H$. The unit sphere cuts that plane in a circle of positive radius and there are at most two tangents through the midpoint. This finite rule can be applied when the actual support and its neighbors are specified. A general contact-graph cover may carry the actual support on extra edges.

## Positive control for high-degree vertices

The seven pairs in `seven_contact_control.py` are half-angle parameters of seven axes contacting a common anchor at exactly $\sqrt{2-\sqrt2}$. The preceding one-parent formula constructs the exact unit feet. The checker verifies with rational interval arithmetic that all 21 neighbor–neighbor distances strictly exceed $391/500$. Thus a proof excluding the five- and six-valent trees must also use the remaining axes or other contacts. This construction has eight axes.

Run the two checkers with assertions enabled.

```sh
python3 three_trees.py
python3 two_parent_orders.py
python3 seven_contact_control.py
```

The 732 maximizing graphs are covered by three spanning tree shapes, each of maximum degree at most four. The replay verifies embeddings and uses six of the graphs to prove that every pair of tree shapes misses at least one graph. These three shapes apply to the maximizing representative, where the common contact clearance is itself a parameter.

The [four-hub census](three_hubs.md) retains 600 spanning templates. The same three trees cover all 600, and the six witnesses proving minimality remain in this catalog. The two-parent order checker gives four, five, six and seven two-parent steps on 133, 407, 57 and 3 templates respectively. Including the unknown clearance, these use 13, 12, 11 and 10 continuous parameters respectively, together with the finite algebraic choices described above.
