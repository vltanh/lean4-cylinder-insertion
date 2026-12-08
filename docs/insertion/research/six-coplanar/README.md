# Six axes with coplanar directions

**Theorem.** In any nine-axis insertion at the eight-ring radius, the directions of every six of the axes span three dimensions. In particular, if there are three parallel pairs, their three directions are linearly independent. The proof includes equality in the required clearance.

Any plane containing five axes' directions must contain two doublet directions and one singleton direction. Indeed four distinct directions in one plane would require three height gaps of at least $d$, and each direction occurs at most twice. With two doublets in the configuration there is at most one such plane. With three doublets, each such plane is a side of the triangle of their directions. The [source bundle](../../IMPORT_STATUS.md) lists the possible dependencies in `research/three-doublets/incidences/README.md`.

Assume that a nine-axis insertion at $d=2\sin(\pi/8)$ contains six axes whose directions lie in one plane. Rotate the plane to horizontal. Nonparallel horizontal axes have distance equal to their height difference. On sorting the six heights, each change of direction uses at least $d$ of the total range of two. Because $3d>2$, there are at most three consecutive direction blocks. Each direction occurs at most twice by the parallel-triple exclusion in the source bundle (`classification/README.md`). Hence there are exactly three doublets, consecutively ordered $A,A,B,B,C,C$. The four-doublet exclusion in the source bundle (`classification/geometry/four_pairs/full_four_pairs.md`) makes the remaining directions distinct. No additional direction can be horizontal because three direction changes would require more than two units of height. Thus this subcase belongs to the three-doublet row.

Let $h=\pi/8$. Each extreme doublet has one member at angular distance at least $h$ from its respective pole since its two feet are separated by at least $2h$. The maximum height of the lower doublet is at least $-\cos h$, and the minimum height of the upper doublet is at most $\cos h$. The two middle feet consequently have heights in $[-(\cos h-d),\cos h-d]$. They must lie on opposite sides of the transverse meridian because each allowed interval on one side has angular width $2\arcsin(\cos h-d)<2h$. Write their feet as $(\pm\cos\beta_\pm,0,\sin\beta_\pm)$, where $|\beta_\pm|<0.160$.

The lowest upper foot and the highest lower foot differ in height by at least $2d$. Hence every extreme foot has polar angle at most $a=\arccos(2d-\cos h)<0.919$ from its own pole. For an extreme doublet use the signed polar meridian coordinate and write its feet at $t\pm H$. Then $h\le H\le a$ and $|t|\le a-H$. There are two possibilities for each extreme.

- If $H<\arcsin d$, the endpoint chord is shorter than $2d$. Along the normal common to the extreme direction and an outsider, the outsider projection cannot separate the endpoint projections by at least $d$ on both sides. Thus both endpoint projections lie on the same side with clearance $d$. To see that the entire short arc clears, the allowable projections form a closed circular cap on that meridian, and the complementary open cap has length at least $2\arccos(1-d)>2a$. A component of the forbidden cap cannot fit between the two endpoints along the short arc. The central arc of half-width $h$ therefore clears every outsider. Its center satisfies $|t|<0.529$.
- If $H\ge\arcsin d$, keep the two actual endpoints. Then $0.869<H<0.921$ and $|t|<0.054$.

Reflection interchanges the extremes, leaving three cases. The verifier uses the short-arc sample for each narrow extreme and both endpoint intervals for each wide extreme.

| Extreme pairs | Initial ranges | Domains checked | Pose refinements | Greatest depth | Result |
|---|---:|---:|---:|---:|---|
| Narrow and narrow | 36 | 2,653,422 | 1,009,144 | 20 | Excluded |
| Narrow and wide | 12 | 23,316 | 6,294 | 11 | Excluded |
| Wide and wide | — | — | — | — | Excluded by the height inequality below |

The [complete run table](cover.csv) records all 48 ranges. From this directory, run `python3 replay.py --workers 4` to rebuild the interval checker and reproduce the proof. Run `python3 replay.py --check-table` to verify the rational constants and completeness of the initial ranges only.

By compactness there is also a uniform positive separation from this degeneracy. If a sequence of feasible configurations had six directions approaching one plane, compactness of the unit frames and the plane normal would give a limiting configuration with six coplanar directions. At every fixed pair of affine line parameters, the distance between the two points in the limit is still at least $d$. Taking the infimum over parameters shows that each limiting pair retains the required clearance, including when two directions become parallel. This contradicts the theorem. No numerical margin is required here.

## Both extremes wide is impossible

The largest lower height is at least $-\cos H_A$, and the smallest upper height is at most $\cos H_C$. They differ by at least $2d$ because of the intervening middle group. If both pairs are wide the difference is at most $2\sqrt{1-d^2}<2d$, since $d^2=2-\sqrt2>1/2$. This eliminates the whole wide/wide row without a computer.

For a single wide extreme orient it above the middle. Every middle angle then belongs to $[-0.160,-0.122]$. The narrow lower group has $|t_A|\le\arccos(2d-\sqrt{1-d^2})-h<0.088$. These bounds follow by retaining the larger endpoint polar angle $H_A+|t_A|$ in the same height comparison.

## Certifying a closed parameter box

For each pair of extreme-anchor boxes, the checker covers the possible placements of each outsider with pose boxes. It removes a pose box only when a pair of lines admits rational point parameters at which their distance, including the certified Euclidean error of both frames, is strictly below $153/200<d$. The test uses the rational trigonometric enclosures from the [seven-axis verifier](../../classification/geometry/verify_seven.cpp). Varying the azimuth at the center of the other coordinates displaces a point by at most its horizontal radius times the azimuth change. Vary the tilt next, then the phase. This gives the sharper error bounds in `meridian` and `outsider`. The floating-point shortcut can only skip a proposed rejection.

In the resulting graph, distinct boxes are adjacent unless their lines conflict. Two actual outsiders cannot occupy the same initial box, as verified by a diameter check. Therefore three simultaneous outsiders require three boxes forming a triangle. The checker removes vertices belonging to no triangle. If vertices remain, it either bisects a shared anchor coordinate (covering both children) or bisects the same coordinate of every surviving pose box. Any actual triple survives in at least one child assignment. A reported pass requires exhaustion. When reflecting across the vertical plane $xz$, all middle feet stay fixed, and the unoriented azimuth of the lower extreme maps from $a$ to $\pi-a$. It suffices to cover $0\le a\le\pi/2$ by the lower half of an even azimuth grid on $[0,22/7]$.

Build with a C++17 compiler and GMP using the command below. The seven numerical arguments are outsider grid scale, number of extreme azimuth intervals, number of narrow offset intervals, number of intervals for each middle angle, lower-wide flag, upper-wide flag, and middle-angle pair index. Two optional integers give the first and the past-the-end lower-anchor indices. Index limits count both azimuth and offset.

~~~sh
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined verify.cpp -lgmpxx -lgmp -o /tmp/check-six
~~~

A half-turn about the vertical axis flips both signed extreme offsets and interchanges the middle labels. We may therefore choose $t_A\ge0$ after reducing the azimuth. When both extreme groups are narrow, reflection in the horizontal plane also permits choosing $|t_C|\le t_A$. During subdivision the checker discards an offset or middle-angle half interval only if this sign convention or the outward-rounded height inequalities already fail on the entire half interval. All runs using individually ordered middle-angle indices must cover all such indices unless another documented symmetry reduces that list. The pose-pair cache compares exact identifiers. A pair of child boxes can be discarded whenever their parent boxes participate in no feasible triangle of the previous graph.
