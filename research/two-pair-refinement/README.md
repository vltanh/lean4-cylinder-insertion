# Two parallel pairs in selected sign classes

For nine tangent axes of clearance at least $2\sin(\pi/8)$, sign classes 102, 114, 121, 158, 170, 184, 201, 207, 220, 221, 224, 240, 259, 273, 274, 390, 445, 486, 497, 518, 570, 603, 617, 682, 769, 771, 779, 795, 814, 830, 840, 843, 891, 896, 928, 949, 953, 956 and 1004 exclude the partition $2+2+1+1+1+1+1$. The [projection tests](../two-doublet-coverage/projection-proof.md) enumerate the seven-direction determinant words for every canonical placement of the parallel pairs.

| Sign class | Grouped shapes | Projected frames | After archived restrictions | After width inference | Distinct terminal restrictions up to symmetry |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 102 | 57 | 122,233 | 509 | 100 | 100 |
| 114 | 145 | 52,900 | 182 | 86 | 86 |
| 121 | 146 | 37,802 | 117 | 93 | 93 |
| 158 | 143 | 28,143 | 213 | 121 | 121 |
| 170 | 83 | 32,129 | 134 | 56 | 53 |
| 184 | 147 | 11,349 | 45 | 44 | 44 |
| 201 | 148 | 47,257 | 511 | 117 | 117 |
| 207 | 161 | 66,729 | 305 | 4 | 4 |
| 220 | 146 | 142,765 | 471 | 142 | 142 |
| 221 | 143 | 43,988 | 112 | 44 | 44 |
| 224 | 269 | 41,488 | 70 | 68 | 59 |
| 240 | 96 | 72,813 | 134 | 0 | 0 |
| 259 | 84 | 31,404 | 172 | 94 | 94 |
| 273 | 148 | 27,883 | 118 | 55 | 55 |
| 274 | 146 | 36,736 | 366 | 91 | 91 |
| 390 | 93 | 71,965 | 268 | 0 | 0 |
| 445 | 151 | 29,450 | 193 | 69 | 69 |
| 486 | 274 | 45,677 | 250 | 64 | 64 |
| 497 | 146 | 28,255 | 249 | 105 | 105 |
| 518 | 93 | 46,310 | 186 | 4 | 4 |
| 570 | 161 | 53,444 | 118 | 22 | 22 |
| 603 | 150 | 36,910 | 157 | 44 | 44 |
| 617 | 53 | 11,398 | 83 | 26 | 26 |
| 682 | 91 | 152,093 | 233 | 133 | 133 |
| 769 | 83 | 37,167 | 43 | 39 | 25 |
| 771 | 145 | 116,121 | 371 | 37 | 37 |
| 779 | 270 | 51,601 | 81 | 5 | 5 |
| 795 | 148 | 33,192 | 93 | 24 | 21 |
| 814 | 160 | 69,044 | 142 | 42 | 42 |
| 830 | 275 | 69,749 | 274 | 87 | 87 |
| 840 | 272 | 41,269 | 326 | 126 | 126 |
| 843 | 161 | 80,541 | 69 | 66 | 64 |
| 891 | 273 | 48,875 | 138 | 80 | 80 |
| 896 | 148 | 71,109 | 294 | 33 | 33 |
| 928 | 52 | 24,300 | 278 | 156 | 156 |
| 949 | 144 | 24,336 | 68 | 16 | 10 |
| 953 | 47 | 75,639 | 122 | 35 | 35 |
| 956 | 145 | 19,149 | 260 | 152 | 152 |
| 1004 | 91 | 30,685 | 49 | 38 | 38 |

In class 207, 305 of the 66,729 projected frames survive the archived restrictions. Exterior capacity excludes 170. Strengthening the parallel-pair widths covers another 131. Two of the final four frames use joint ray-sector bounds, one uses joint foot-sector bounds, and one uses parallel transport at every pivot.

In class 221, the inherited restrictions leave 112 projected frames. The sign-specific exterior capacity excludes 63, and width inference makes five more match existing restrictions. The remaining 44 have seven-direction angular certificates. For two of these, the verifier enumerates the possible sectors of both feet about a parallel direction. Each sector choice bounds differences of ray azimuths. Closing those bounds under addition and retaining the disjunction over all feasible sector choices permits the same inequalities to be used with parallel transport. One other frame uses the certified fine table of weighted clearance bounds together with the centering constraints. [Sector enumeration](../three-doublets/star.py) · [Exterior width inference](../straddled-outsiders/exterior_signs.md) · [Parallel transport](../straddled-outsiders/universal_turn.md)

In class 224, the archived restrictions cover 41,418 of the 41,488 projected frames before width inference. Two of the remaining 70 match archived restrictions after their widths are strengthened. The final 68 frames are covered by 59 angular restrictions, including four on fewer than seven directions. The seven-direction checks also use the [same-branch bearing span](../straddled-outsiders/README.md) and the spherical hemisphere inequalities.

In class 240, the [wide-pair exterior bound](../straddled-outsiders/exterior_capacity.md) excludes 133 of the last 134 frames. In the remaining frame, the inferred width gives an archived angular restriction.

In class 390, the wide-pair exterior test excludes 241 of the 268 frames left by inherited restrictions. All 27 others match inherited restrictions at their inferred widths. In class 795, exterior counts eliminate 47 of 93 frames and width inference eliminates 22 more. The remaining 24 frames match 21 terminal restrictions. Four use joint sector bounds that retain the foot azimuths along with the incident normal rays. Both classes also use the positive-circuit four-direction exclusions. [Four-direction proofs](../four-direction-cells/README.md) · [Foot-sector bounds](foot_sector_blocks.py)

In class 518, exterior capacity eliminates 72 of the 186 frames left by inherited restrictions. Width inference resolves another 110. Three of the final four frames use joint constraints on incident rays, and the fourth uses strict angular inequalities. Two inherited four-direction exclusions come from the [projective certificate table](../four-direction-cells/projective.md).

In class 570, two strict angular contradictions and a coordinate interval proof cover the final 22 frames. The interval proof handles 20 determinant words in two layouts. Class 603 has 44 terminal words in a third layout. In every layout, one parallel pair straddles the other. The straddled pair has two positive and three negative exterior feet, forcing its half-width between 80.625° and 87°. The coordinate checker fixes this pair, keeps the two feet of the incoming pair on a common direction, and bisects all surviving placements of the five singleton axes. [Nested-pair coordinates and replay](signed_pair.md)

In class 814, nine strict angular contradictions and two nested layouts exclude the final 42 frames. In the first layout, B straddles three singleton axes and the exterior split is one positive and three negative, giving the half-width cover from 76° to 87°. The second layout has the same half-width cover as class 570. [Nested-pair coordinates](signed_pair.md)

In class 114, four nested incoming layouts cover 86 remaining determinant words. The incoming pair has either two exterior feet of each sign or four exterior feet on one side. These counts narrow its width before computing the allowed exterior normal bearings. [Nested-pair coordinates](signed_pair.md)

In class 259, three nested layouts cover 94 remaining determinant words. Both pairs have width at least 152°. The incoming pair has either a two-and-two or a one-and-two split among its exterior feet. [Nested-pair coordinates](signed_pair.md)

In class 486, four signed families cover 64 remaining determinant words. Two families have the same crossing layout and different exterior splits at the pivot, requiring different half-width bands. [Nested-pair coordinates](signed_pair.md)

In class 121, four nested-pair families exclude the final 93 determinant words. The families distinguish the exterior sign counts at both parallel pairs. Across these families, the interval replay covers 5,669,899 assignments in 228,172,375 boxes with three shards per half-width band. [Nested-pair coordinates](signed_pair.md)

In class 170, ten strict angular contradictions and 43 determinant words in two nested layouts cover the 56 final frames up to symmetry. Both layouts have two positive and two negative exterior feet, giving the half-width cover from 80° to 90°, including antipodal pivot feet. [Nested-pair coordinates](signed_pair.md)

In class 273, eight terminal words have strict angular contradictions. The other 47 words fall into two nested layouts. A layout with an exterior split of one and two can have either one or two positive feet. Its interval proof includes all half-widths from 76° to 90°. [Nested-pair coordinates](signed_pair.md)

In class 949, 68 of the 24,336 projected frames survive the archived restrictions. Width inference makes 52 more match those restrictions. The final 16 frames reduce to ten angular systems, seven certified by the joint ray-sector bounds and three by the joint foot-sector bounds. The four-direction check for shape `1233-001231` covers 34,192 interval boxes.

In class 617, the archived restrictions leave 83 projected frames. Exterior capacity excludes two, and the width tests and archived restrictions cover 55 more. Each of the remaining 26 has a seven-direction angular proof. Three use the midpoint of the parallel feet and one uses the sign of the spherical cosine law.

In class 779, the archived restrictions leave 81 of 51,601 projected frames. Width inference and inherited restrictions cover 76 more. Four remaining frames use the parallel-foot midpoint inequalities and one uses the spherical cosine comparisons.

For a pivot pair of angular width $2h$ and a straddled outsider, let $a$ be the acute angle between the pivot chord and the common normal. Subtracting the two endpoint projections gives $\sin h\cos a\ge7653/10000$. The chord is perpendicular to the midpoint direction. For an exterior outsider the acute deviation $b$ from the midpoint direction instead satisfies $b+h<103.6^\circ$, by the exterior sign bound. If the pivot foot azimuths are $p,q$, their midpoint line has azimuth $(p+q)/2$ modulo $180^\circ$, including at antipodal feet. The checker folds the doubled difference to each normal ray and uses outward rational sine bounds on each width band. [Midpoint inequalities](pivot_midpoint.py) · [Exterior signs](../straddled-outsiders/exterior_signs.md)

For a spherical triangle with vertex angle $C$ and opposite side $c$, $\cos C$ has the sign of $\cos c-\cos a\cos b$. On each non-right side $t$ the checker uses $-16\log_2|\cos t|$ to compare the magnitudes by addition. It bounds the logarithms at six interior angles by raising rational cosine enclosures to the sixteenth power and comparing with powers of two. A right side gives a separate linear sign condition. [Spherical cosine comparisons](cosine_side_order.py)

Class 843 has 161 grouped shapes. The archived restrictions cover 80,472 of the 80,541 projected frames before width inference. Width inference covers three more directly. Sixty seven-direction systems and four six-direction restrictions cover the remaining 66 frames up to symmetry. The [transport inequalities](../straddled-outsiders/universal_turn.md) bound the chord between two feet after parallel transport about a third direction. One system also uses the [exterior capacity bound](../straddled-outsiders/exterior_capacity.md) at a foot separation of 174°.

The seven directions can be made generic while preserving the signed inequalities at the rational clearance used by the angular checkers. Reversing all seven directions preserves every crossing sign and complements the 35 triple determinants. The verifier retains the representative with first bit zero.

For a parallel pair whose feet subtend an angle below $152^\circ$, both feet lie in each relevant signed cap, each of half-width below $104^\circ$. The minor arc lies in every such cap. Since the feet are at least $45^\circ$ apart, the cap centers lie within $104^\circ-45^\circ/2<90^\circ$ of the arc midpoint. Required signed normal rays outside every open semicircle therefore force width at least $152^\circ$. The verifier applies the stronger width to the indicated frames. [Width inference and normalization](../foot-triangle-cells/cap_catalogue.md)

Of the 2,495 terminal systems, 249 contradict the strict spherical triangle half-excess, facing-angle and parallel-foot width constraints. The other tests may also use spherical side comparisons, hemisphere constraints, a foot dot product above $0.54$, the three-foot diameter bound, and centering wide parallel pairs. [Half-side inequalities](../half-side-cells/README.md) · [Closest-foot bound](../foot-distance-kernel/README.md) · [Foot triangles](../foot-triples/README.md) · [Centered pairs](../reflected-doublet-cells/README.md)

In class 1004, simultaneous small tilts of the parallel pairs give the reflected-conflict graph on nine axes. Its constraints record, among other conditions, that every four vertices contain an edge and that the graph has between 11 and 34 edges. Cross-group reflected distances can be kept distinct from $3/4$ by a generic perturbation. The meridional tests also use the bound of three straddled outsiders per branch. One terminal chooses feet maximizing their sum of azimuths before perturbing the directions. Each foot has an active clearance or retained width constraint opposing its prescribed motion. The fixed directions of these extrema admit the same generic perturbation as the original directions, so their determinant word agrees. The last terminal couples its triangle excesses to the common spherical sides and direction determinants by the polar-volume identity. [Reflected graph](../reflected-doublet-cells/README.md) · [Branch and width bounds](../straddled-outsiders/README.md) · [Extremal contacts](../wide-doublet-cells/README.md) · [Polar-volume identity](../induced-cells/README.md)

## Signed meridional turn

Orient each outsider direction $u_i$ straddled by the pivot $z$ so that $n_i=(z\times u_i)/\|z\times u_i\|$ points toward the same pivot foot. Write $q_i=n_i\times u_i$, so that $(q_i,n_i)$ is a positively oriented basis at $u_i$. An outsider foot has the form $p_i=s_i\cos\phi_i\,q_i+\sin\phi_i\,n_i$, with $s_i=\pm1$. The angular model's branch flag is true for $s_i=-1$. Indeed, in the model's original transverse coordinates the sign of the sine of the azimuth from the increasing-label normal $N$ to the foot is the opposite of the sign of $p_i\cdot(N\times u_i^{\mathrm{original}})$. Orienting the normal and direction outward introduces precisely the label-order sign in the branch flag.

For outsiders with distinct directions let $T$ transport from $u_j$ to $u_i$ along their shorter great-circle arc. Write $B,C$ for the spherical angles at $u_i,u_j$ of the oriented triangle $(z,u_i,u_j)$ and $d=\operatorname{sgn}\det(z,u_i,u_j)$. The signed angle from $q_i$ to $Tq_j$ is
$$
\theta=d(180^\circ-B-C)\pmod{360^\circ}.
$$
Both $-q_i$ and $-q_j$ point toward $z$. At $u_i$ the signed angle from $-q_i$ to the tangent pointing toward $u_j$ is $-dB$. The tangent at $u_j$ pointing back to $u_i$ transports to the opposite of that first tangent. Turning from the returning tangent to $-q_j$ contributes $-dC$. These three turns give the formula. Equal oriented outsider directions have $\theta=0$.

For equal branches $s_i=s_j=s$, the transported feet differ in phase by $\theta+s(\phi_j-\phi_i)$. Transport fixes the common normal of the two lines, so their clearance is at most the chord $\|p_i-Tp_j\|$. For equal directions this chord is the parallel clearance. The absolute phase difference therefore exceeds $44.98^\circ$ at $7653/10000$, as verified by the meridional capacity check. For opposite branches, replacing $p_j$ by $-p_j$ changes its branch and its signed height. When the reflected-conflict flag is false on this cross-group pair, its reflected clearance is at least $3/4$. Thus $|\theta-s(\phi_i+\phi_j)|>44^\circ$, since $2\sin(22^\circ)<3/4$. The checker uses this reflected inequality only across distinct directions.

In class 840, five nested-pair families exclude the final 126 determinant words among 41,269 projected orders. The interval replay covers 9,215,436 assignments in 285,261,698 boxes with three shards per half-width band. [Nested-pair coordinates](signed_pair.md)

In class 102, 5 nested-pair families cover the last 100 determinant words. The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 158, 4 nested-pair families cover 105 terminal determinant words. Mutually exterior parallel pairs account for the other 16. [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 201, the six-straddler bound excludes two projected orders. Nine nested-pair families cover another 93 terminal determinant words. Mutually exterior parallel pairs account for the other 24. [Six-straddler bound](../straddled-outsiders/six_outsiders.md) · [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 220, 6 nested-pair families cover 130 terminal determinant words. Mutually exterior parallel pairs account for the other 12. [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 274, 7 nested-pair families cover the last 91 determinant words. The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 445, 4 nested-pair families cover 60 terminal determinant words. Mutually exterior parallel pairs account for the other 9. [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 497, 8 nested-pair families cover 82 terminal determinant words. Mutually exterior parallel pairs account for the other 23. [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 682, three terminal words use a nested-pair layout. For the other 130, the two parallel pairs project to disjoint intervals on their common normal. Switching the two pairs puts 112 of these words in the same coordinate layout. [Mutually exterior pairs](mutually_exterior.md)

In class 771, 4 nested-pair families cover 27 terminal determinant words. Mutually exterior parallel pairs account for the other 10. [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 830, 6 nested-pair families cover the last 87 determinant words. The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 891, 5 nested-pair families cover the last 80 determinant words. The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 896, 5 nested-pair families cover 21 terminal determinant words. Mutually exterior parallel pairs account for the other 12. [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 928, 6 nested-pair families cover the last 156 determinant words. The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

In class 956, 7 nested-pair families cover 146 terminal determinant words. Mutually exterior parallel pairs account for the other 6. [Exterior coordinates](mutually_exterior.md) The verifier fixes the exterior sign counts at both parallel pairs before checking the incoming direction and the five singleton axes. [Nested-pair coordinates](signed_pair.md)

## Replay

The replay checks 693 inherited restrictions and 2,495 terminal systems, regenerates the primary sign masks and pair placements, and proves that all 2,063,898 projected frames are covered. Run from the repository root with a C++17 compiler and libz3 available.

```sh
python3 research/two-pair-refinement/replay.py --workers 4
```
