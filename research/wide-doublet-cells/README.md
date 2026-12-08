# Two-doublet classes 181, 187, 418, 482, 898 and 951

At clearance $d=\sqrt{2-\sqrt2}$, these primary sign classes are impossible for nine tangent lines with direction multiplicities $(2,2,1,1,1,1,1)$. The [seven-direction projection](../two-doublet-coverage/projection-proof.md) and the exact cover give the following counts.

| Primary sign class | Regenerated group-and-direction assignments |
| ---: | ---: |
| 181 | 10,044 |
| 187 | 30,175 |
| 418 | 8,270 |
| 482 | 28,154 |
| 898 | 9,752 |
| 951 | 7,964 |

All 94,359 assignments contain one of 147 excluded restrictions. The 27 eight-axis restrictions using the interval or contact arguments appear below.

The cover also uses the positive four-direction circuit `1233-203230` with determinant word 5, up to overall reversal of the triple signs. Its [four-direction interval checker](../four-direction-cells/check.cpp) verifies the contradiction before the seven-direction restriction transfer.

## A 45-degree interval bound for a wide parallel pair

Let $a,b$ be the two foot azimuths of a doublet on its transverse unit circle, with minor separation at least $90^\circ$. Retain any six axes in other direction groups. For each retained outsider choose the sign of its clearance at $a$. Orient their common normal to give that sign. If the outsider's height on that normal is $y$, then the angles at which the moving parallel line keeps the signed clearance form a closed circular arc $[C-B,C+B]$ with $\cos B=y+d$, where $C$ is the normal azimuth. Since $y\ge-1$, $B<104^\circ$. Lift each of the six arcs to an interval through the same real representative of $a$. Let their intersection be $I$.

**Its length is strictly below $45^\circ$.** Otherwise $I\cap[a-45^\circ,a+45^\circ]$ has length at least $45^\circ$, since both intervals contain $a$ and the latter extends $45^\circ$ on each side. Choose two azimuths in that intersection separated by exactly $45^\circ$. Each is at least $45^\circ$ from $b$ in spherical distance. The two resulting axes, the original axis at $b$, and the six outsiders would be nine admissible axes including three parallel axes. The catalogue excludes that multiplicity at $d$.

The same argument applies with $a,b$ exchanged. It applies directly to eight axes and to every single deletion among the seven outsiders of a nine-axis configuration. The ordinary straddling-doublet width bound is $99^\circ$ and the wide-doublet bound is $152^\circ$, so both qualify.

For the linear check let $m=90^\circ-B$ and let $z$ be the signed angular height of the pivot foot toward the normal. Write the outsider's signed angular height as $h$. In the unperturbed configuration $\sin m-\sin h=d$. The angular distances of $a$ to the closer and farther endpoints of its interval are $z-m$ and $180^\circ-z-m$. The cyclic order chooses which is the left distance. The intersection length is the minimum left distance plus the minimum right distance. The checker compares this sum with $45.001^\circ$, using an auxiliary real threshold for the two minima. Rational sine enclosures exclude height pairs with $\sin m-\sin h>0.766$.

The argument starts at the exact clearance. Under an arbitrarily small generic rigid rotation of the direction groups, keep each original $m$ fixed. Each signed height and left or right endpoint distance varies continuously, including when the foot passes its cap center. The $0.001^\circ$ margins permit sufficiently small rotations at equality. Since $d<0.766$, the upper height cuts persist as well.

## Extremal contacts at prescribed azimuth senses

Fix the directions and signed cross-group relations of any candidate subconfiguration at $d$. At each foot choose a sense of rotation. A fixed common normal to any one outsider cuts out a single azimuth chart for the foot. The signed projection of the foot there is at least $d-1$, regardless of the outsider's foot position. Every feasible location lies in the interior of a fixed chart of width $360^\circ$, since the resulting arc has half-width below $104^\circ$. The set of all feasible foot vectors lifts compactly into the product of these charts. Retain in this compact set the known within-doublet lower widths.

Maximize the sum of the azimuths, with each sign chosen according to its prescribed sense. At a maximizing configuration each individual foot has an active constraint whose signed derivative along that sense is nonpositive. Indeed, if every active constraint had a positive derivative, moving that single foot sufficiently little would preserve all inequalities and increase the sum. A blocking cross-group constraint is an exact contact at $d$. If the orientation of its common normal has azimuth $C$, the signed projection varies as $\cos(a-C)$, so the derivative for increasing $a$ is $-\sin(a-C)$. At a zero derivative only the center is possible, since the signed projection is at least $d-1$. The linear check allows the signed angular height to be at least $89.999^\circ$ in a perturbation of this boundary case.

A within-doublet angular-width floor can also supply this constraint. The checker explicitly allows a floor that is imposed only by retention or weakening. When a doublet itself straddles an outsider, its width is strictly greater than $99^\circ$ at $d$. When a pair is straddled by another doublet, its width is strictly greater than $152^\circ$. The interval of permitted scalar projections lies within $[-(1-d),1-d]$, giving two azimuth intervals of width below $28^\circ$, and the two feet at separation at least $45^\circ$ must use opposite intervals. Hence these coarse floors cannot create an additional active constraint if their corresponding relation is present in the retained groups.

The selected extrema and contacts precede generic direction perturbation. The signed clearances of actual contacts then stay below $0.766$ and above the lower bound of the angular system. Reorienting, reflecting and relabeling a forbidden frame transfers its exclusion to every representation in the established restriction checker. The new local kernels are replayed in their original representations before this transfer.

The hemisphere identities express the azimuth gaps as marginal probabilities of a uniform spherical hemisphere. The shared spherical sine rule couples the three incident angles of every direction triple across the restricted frame. At an interval boundary, the full weighted lower envelopes for $\sin m-\sin h\ge 0.765$ can be applied alongside its upper bound because its value before perturbation equals $d$. The checker uses these established envelopes in the two indicated rows.

| Signed shape | Determinant words | Extra constraints |
| --- | --- | --- |
| `113333-000020230010011` | 311537 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `113333-000220202001111` | 49921 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `113333-002222022101011` | 154020 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `123333-200000012101101` | 516161 | wide-pair intervals, extremal contacts, negative senses at 0, 1, 2, 3, 4, convex secants, hemisphere, shared sine rule |
| `123333-200000223010110` | 463795 | wide-pair intervals |
| `123333-200000223010110` | 126028 | wide-pair intervals, hemisphere, weighted lower envelopes |
| `123333-200000223010110` | 60492, 388172 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `123333-200020022110010` | 431711, 433790 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `123333-200020122100101` | 471237 | wide-pair intervals, extremal contacts, negative senses at 0, 1, 2, 3, 4, convex secants, hemisphere, shared sine rule |
| `123333-200020122101110` | 367214 | wide-pair intervals, extremal contacts, negative senses at 0, 1, 2, 3, 4, convex secants, hemisphere, shared sine rule |
| `123333-200020122101110` | 367210 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `123333-200020220111010` | 149139 | wide-pair intervals, extremal contacts, negative senses at 0, 1, 2, 3, 4, convex secants, hemisphere, shared sine rule |
| `123333-200020222011101` | 505932 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, convex secants, hemisphere, shared sine rule |
| `123333-200020230001000` | 345443 | wide-pair intervals |
| `123333-200020230001000` | 178844 | wide-pair intervals, hemisphere, weighted lower envelopes |
| `123333-200020230001100` | 345187 | wide-pair intervals, extremal contacts, negative senses at 0, 2, 3, convex secants |
| `123333-200020230011000` | 350562 | safe arcs, minimum widths, negative senses at 0, 1, 2, 4, convex secants, hemisphere, shared sine rule |
| `123333-200020230101010` | 345443 | wide-pair intervals, extremal contacts, negative senses at 0, 1, 2, 3, 4, convex secants, hemisphere, shared sine rule |
| `123333-200020230101100` | 345699 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `123333-200020231011010` | 173725 | safe arcs, minimum widths, negative senses at 0, 1, 2, 4, convex secants, hemisphere, shared sine rule |
| `123333-200020232001000` | 178876, 345411 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `123333-200020232001100` | 345155 | wide-pair intervals, extremal contacts, negative senses at 0, 1, 2, 3, 4, convex secants, hemisphere, shared sine rule |
| `123333-200022230001100` | 349251 | wide-pair intervals, extremal contacts, negative senses at 1, 3, 5, hemisphere, shared sine rule |
| `123333-200220122011011` | 173721 | wide-pair intervals, extremal contacts, negative senses at 0, 1, 2, 3, 4, convex secants, hemisphere, shared sine rule |

## Convex upper envelope at a contact

Put $c=383/500$. If $\sin x-\sin y\le c$ for folded heights in degrees, then $x\le f(y)=\arcsin(\sin y+c)$ whenever the argument is below 1. On angles expressed in radians,
$$
f''(y)=\frac{c(1+\sin y\,\sin f(y))}{\cos^3 f(y)}\ge 0 .
$$
Consequently the secant between two outward upper bounds for $f$ majorizes the entire graph between those endpoints. At each knot from $-90$ through $13$ degrees the checker verifies, by rational sine bounds, an upper ordinate to the next hundredth of a degree. This gives an upper bound on $m$ conditional on the signed outsider height, and an upper bound on either signed height of a true contact conditional on the other. For each outsider the two interval boundary heights are identical when the choice of signed normal agrees at the two pivots. When the outsider is between the pivots, their respective boundary heights satisfy $\sin m_1+\sin m_2=2d$. The existing weighted split-cap lower bounds therefore apply to this pair.

## Safe arc about a retained mate

If a pivot has a parallel mate, all replacements at least $45^\circ$ from the mate lie in a $270^\circ$ arc containing the pivot. Intersect the signed cap intervals with the lift of this safe arc through the pivot. For $k$ retained outsiders, the intersection must have length strictly below $(7-k)45^\circ$, provided $3\le k\le6$. Otherwise its leftmost $8-k$ points spaced by $45^\circ$, together with the mate and the outsiders, give nine axes including at least three parallel axes. The outermost replacement points are at most $180^\circ$ apart in this range, so every pair clears the required chord. For a singleton pivot there is no mate. Its intersection with $k$ outsider caps must have length below $(8-k)45^\circ$ by placing $9-k$ points. Their span is at most $225^\circ$, which also leaves enough distance between the two ends. The two slacks of the safe arc are $t-45^\circ$ and $315^\circ-t$, where $t$ is the positive angular distance from the mate to the pivot.

In the minimum-width variant, maximize the sum of the chosen signed singleton azimuths minus the sum of the minor separations of the doublets. Moving either endpoint toward its mate improves this objective, so at least one active constraint must block each such motion. For an antipodal pair either sense decreases its width. The checker chooses the increasing or decreasing azimuthal sense according to the position of the mate in its circle. If the pair is antipodal before generic perturbation, both senses have a blocking constraint. Rigid rotation leaves the pair separation fixed. If an inherited width floor is attained it may provide the blocking constraint.

Run `python3 research/wide-doublet-cells/replay.py --workers 4` from the repository root.
