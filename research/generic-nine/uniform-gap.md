# A uniform gap for nine axes containing a homogeneous eight

Let the clearance of nine lines tangent to the unit sphere be the minimum of their 36 pair distances. Call the configuration generic if every direction triple is linearly independent. Eight skew axes are homogeneous if they can be oriented so that all their pairwise Plücker signs agree.

**Theorem.** There is an $\eta>0$ such that every generic nine-axis configuration containing a homogeneous eight has clearance at most $d_*-\eta$, where $d_*=2\sin(\pi/8)$. The same $\eta$ works for every realization of all five corresponding sign labels. This compactness proof establishes existence. The [quantitative proof](explicit-gap.md) gives $\eta=10^{-24}$. The [stronger boundary proof](boundary-cycles.md) gives $\eta=8\cdot10^{-11}$.

PR #4 proves the nonconvex order-type exclusion, the convex cycle estimate, and the limiting obstruction at an insertion. The uniform assertion follows by applying those results to a sequence of arbitrary nine-axis frames that approaches the threshold. Its only endpoint geometry input concerns eight coplanar directions. [Homogeneous-eight proof](https://github.com/vltanh/lean4-cylinder-insertion/blob/0e2102ea40989e9ce89d14b08e111bbc1d61c83b/classification/homogeneous/proof.md) · [Eight coplanar directions](https://github.com/vltanh/lean4-cylinder-insertion/blob/0e2102ea40989e9ce89d14b08e111bbc1d61c83b/classification/geometry/basic.md#no-eight-coplanar-directions-among-nine)

## Proof

If the assertion fails, choose configurations with clearances $c_k>d_*-1/k$. Relabel and orient their axes so the first eight are homogeneous and reflect each configuration if needed to make the 28 signs positive. Write $(p_i^{(k)},u_i^{(k)})$ for each unit foot and perpendicular unit direction. These nine frames range over a compact space. Pass to a subsequence on which they converge to frames $(p_i,u_i)$.

For each fixed pair $i,j$ and all real $a,b$ we have
$$
\|p_i^{(k)}+a u_i^{(k)}-p_j^{(k)}-b u_j^{(k)}\|\ge c_k>d_*-1/k.
$$
Passing to the limit for each $a,b$ gives distance at least $d_*$ for the limiting pair. This also covers parallel limiting directions. Hence all nine limiting axes form a packing at the threshold.

For all sufficiently large $k$, $c_k>153/200$. The eight coherently oriented directions lie in an open hemisphere. Genericity makes their gnomonic projection a simple order type, and PR #4's nonconvex certificates force all eight to be vertices of their spherical convex hull. If the hull has area $A_k$, the convex cycle estimate on its eight boundary edges gives
$$
c_k\le 2\sin((2\pi-A_k)/16),\qquad
0<A_k\le 2\pi-16\arcsin(c_k/2).
$$
In particular $c_k<d_*$. Together with $c_k>d_*-1/k$ this implies $A_k\to0$.

If three of the first eight limiting directions are linearly independent, let $D>0$ be the absolute value of their determinant. For all sufficiently large $k$ their approximating directions $u,v,w$ have $|\det(u,v,w)|\ge D/2$. The hemisphere-convex polygon contains their spherical triangle. Its area is
$$
2\operatorname{atan2}\bigl(|\det(u,v,w)|,1+u\cdot v+v\cdot w+w\cdot u\bigr)
\ \ge\ 2\arctan(D/8)>0,
$$
since the second argument is at most four. This contradicts $A_k\to0$. The first eight limiting directions thus lie in a common plane through the origin. The eight-direction exclusion forbids such a subset in a nine-axis packing of clearance $d_*$. This proves the theorem.

## Which sign labels does this cover?

Switch the chosen eight and reflect so that all 28 internal edges are positive. The only remaining data are the eight signs incident to the ninth vertex. Switching that vertex exchanges the two signs, and permuting the eight sorts them. Let $k\in\{0,1,2,3,4\}$ be the smaller spoke-sign count. There are exactly $k(8-k)$ triangles with negative sign product, each containing the ninth vertex and one spoke of each sign. Switching preserves every triangle product, and reflection reverses all 84. The minority triangle count therefore distinguishes the five classes even if a different homogeneous eight is chosen.

| Smaller spoke-sign count $k$ | Minority triangles | Official label | Vertices whose omission gives a homogeneous eight in the representative |
|---:|---:|---:|---|
| 0 | 0 | 0 | 0 through 8 |
| 1 | 7 | 1023 | 0, 1 |
| 2 | 12 | 717 | 0 |
| 3 | 15 | 972 | 0 |
| 4 | 16 | 165 | 0 |

For a direct replay, generate `/tmp/cylinder-masks.txt` with the commands in [the search notes](search.md#generating-and-checking-an-instance), then run the following Python. Bit $j(j-1)/2+i$ encodes edge $ij$ for $i<j$. On a chosen eight, all triangle products agree exactly when its signs can be made constant. Switching according to edges from a fixed root realizes that constant.

```python
from itertools import combinations
from pathlib import Path

masks = Path("/tmp/cylinder-masks.txt").read_text().splitlines()
assert len(masks) == 1024
for label, mask in enumerate(map(int, masks)):
    def edge(i, j):
        return (mask >> (j * (j - 1) // 2 + i)) & 1

    parity = {
        (i, j, k): edge(i, j) ^ edge(i, k) ^ edge(j, k)
        for i, j, k in combinations(range(9), 3)
    }
    omitted = [
        v for v in range(9)
        if len({s for triple, s in parity.items() if v not in triple}) == 1
    ]
    if omitted:
        count = sum(parity.values())
        print(label, min(count, 84 - count), omitted)
```
