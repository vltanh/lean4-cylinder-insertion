# Short paths near exact foot contact

Let $d=\sqrt{2-\sqrt2}$. In a nine-axis packing at clearance $d$, at least **30 of the 36 squared foot chords exceed $d^2+10^{-14}$**. At least **32 exceed $d^2+10^{-36}$**. The following stronger component sizes also hold.

| Squared chord cutoff | Largest component of the graph of chords at or below the cutoff |
| --- | ---: |
| $d^2+10^{-14}$ | 4 |
| $d^2+10^{-22}$ | 3 |
| $d^2+10^{-36}$ | 2 |

To prove the first two rows, write $\ell=\|p-q\|$ for a chord with $\ell^2\le d^2+\eta$. The foot-to-line distance bound gives $|(q-p)\cdot u_p|\le\sqrt\eta$. Let $w$ be the bearing at $p$ toward $q$ and let $t$ be a unit normal to the plane of $p,q$. Their foot angle $\theta$ satisfies $\sin\theta=\ell\sqrt{1-\ell^2/4}>7/10$: the chord lies between $d$ and 0.7686, and this sine is increasing there. At $d$ it equals $1/\sqrt2$. Thus $|u_p\cdot w|<(10/7)\sqrt\eta$ for positive $\eta$. Both endpoint directions are within $\arcsin((10/7)\sqrt\eta)$ of the edge pole $t$ in projective angle.

All short-chord components are paths by the [path proof](README.md) at 0.7686. On a four- or five-vertex path, choose a middle vertex. Every other vertex is at most two edges away. Its direction is within $4\arcsin((10/7)\sqrt\eta)$ of the chosen direction. For $x$ in this range, $\arcsin x\le 2x$ and $\tan(8x)\le16x$, by the derivative bounds on $[0,1/4]$. The resulting cap has slope below $23\sqrt\eta$. At $\eta=10^{-14}$ the [no-five cap](five_cap.md) rules out a five-vertex path. At $10^{-22}$ the [no-four cap](four_cap.md) rules out a four-vertex path. Nine vertices in paths of size at most four require at least three components and have at most six edges.

At $\eta=10^{-36}$, the middle vertex of any three-vertex path would give a cap of slope below $23\sqrt\eta<10^{-16}$ containing all three directions. The [triple cap theorem](three_cap.md) excludes it. The resulting graph is a matching on nine vertices and therefore has at most four edges.

At $\ell=d$, both endpoint directions are perpendicular to the chord and hence parallel to $p\times q$. Two such edges sharing a vertex would force a parallel triple, already excluded in the [exact ledger](../../checkpoint/ledger_snapshot.json). The exact-contact chord graph is a matching.
