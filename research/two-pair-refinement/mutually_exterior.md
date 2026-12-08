# Mutually exterior parallel pairs

Let A and B be the parallel pairs in a layout in which each pair lies entirely on one side of the other in their projection to the common normal. Write their foot half-widths as $h_A,h_B$. In the 130 orders considered here, both pairs straddle a common singleton and one half-width is at least $76^\circ$. Call that pair W and the other N. Straddling gives $h_N>49.5^\circ$ from the original projection bound. Work at the relaxed clearance $d=7653/10000$ after the usual generic perturbation of the direction groups. [Projection reduction](../two-doublet-coverage/projection-proof.md)

Choose the unit common normal $n$ so A's projected feet are above B's. For pair $i$, write $b_i\in[0,90^\circ]$ for the unoriented deviation of its midpoint direction from $n$. At antipodal feet choose a perpendicular to the chord in the transverse plane. The smaller projection of the two A feet is at most $\cos(h_A+b_A)$, by resolving the feet along their midpoint and chord. The smaller projection of the two negated B feet has the same bound with B's arguments. Thus
$$
d\le\cos(h_A+b_A)+\cos(h_B+b_B).
$$
It follows that $h_N+b_N<59^\circ$, $h_W+b_W<83.5^\circ$ and $b_N<9.5^\circ$. At either pivot, both partner feet are negative exterior feet. Indeed the two have the same exterior sign, and the smaller of their projections in any given orientation is at most $\cos(49.5^\circ)<d$. Two positive feet would both project above the pivot's higher foot by at least $d$ along the normal oriented toward the pivot midpoint, and that higher projection is nonnegative.

For a common straddled singleton C, denote the projective normal angle at a vertex $i$ of the direction triangle by $A_i\in[0,90^\circ]$. The straddling normal at N is within $27^\circ$ of the chord, since $\sin59^\circ\cos27^\circ<d$. The common normal of W,N is within $9.5^\circ$ of the midpoint line at N. Thus $A_N>53.5^\circ$. At C, both common normals lie within $\arcsin(1-d)$ of the line perpendicular to its foot in its transverse plane. This gives $A_C\le 2\arcsin(1-d)$. If $D_{ij}$ is the acute angle between two direction lines, the spherical sine law therefore gives
$$
\sin D_{WN}=\frac{\sin A_C}{\sin A_N}\sin D_{WC}<0.58\sin D_{WC}.
$$
The verifier checks the trigonometric constants using rational bounds. [Calibration and replay](mutually_exterior.py)

In the first layout W is the coordinate pivot. Its exterior counts split one and two. Both feet of N are negative, so the five singleton axes must supply exactly one positive foot. The search covers integer half-width bands from $76^\circ$ through $84^\circ$ and external-pair widths from $99^\circ$ through $118^\circ$. This layout covers 18 determinant words.

In the second layout N is the coordinate pivot. Every exterior foot at N is negative because a positive exterior foot and a straddled direction would give $h_N>76^\circ$. The search covers half-widths from $49^\circ$ through $59^\circ$ and external-pair widths from $152^\circ$ through $167^\circ$. The two order families interchange which pair is wide. Swapping the first two groups preserves their common crossing digit, their incidence digits to the five singletons, and every singleton crossing digit in this layout. The checker allows all determinant orders, so the same replay covers 112 words. It verifies the exterior sign counts for each word. [Exterior sign counts](../straddled-outsiders/exterior_signs.md)

The interval calculation uses both negative external endpoints with one common bearing and inclination and independent phases. It bounds their width, uses the sine-law inequality at common straddled directions and checks the five singleton axes against the crossing signs. The narrow pivot uses the negative-exterior boxes already proved for that half-width range. The lower half of the external pair's inclination suffices by reflection, as in the nested-pair proof. The 48 wide-pivot shards and 60 narrow-pivot shards include both crossing and determinant senses. [Coordinate checker](signed_pair.cpp) · [Narrow-pivot boxes](../straddled-outsiders/check_paired_orders.py) · [Reflection](signed_pair.md)

## Additional wide-pivot layouts

The table counts the external determinant words in each class. All have a common straddled singleton. In each case the two partner feet are negative, so the wide pivot’s sign split determines the number of positive singleton feet. Two positive feet require a half-width greater than $80.625^\circ$ by the exterior capacity bound. Every layout has $h_W<83.5^\circ$ and $h_N<59^\circ$. The checker enumerates both global determinant senses, so each registered word can match the fixed bits directly or after complementing all 35 bits.

| Class | Words | Positive singleton feet | Half-width bands | Free determinant bits |
| ---: | ---: | ---: | --- | ---: |
| 158 | 16 | 2 | 80°–84° | 6 |
| 201 | 18 | 1 | 76°–84° | 6 |
| 201 | 6 | 1 | 76°–84° | 3 |
| 220 | 12 | 1 | 76°–84° | 4 |
| 445 | 9 | 2 | 80°–84° | 4 |
| 497 | 23 | 2 | 80°–84° | 8 |
| 771 | 10 | 1 | 76°–84° | 5 |
| 896 | 12 | 1 | 76°–84° | 4 |
| 956 | 6 | 1 | 76°–84° | 4 |

For a layout with the wide pair first, the verifier swaps the two pair labels. It permutes the crossing digits and determinant triples, changing the determinant sign for a reversed triple. The interval search then uses the wide pair as its coordinate pivot.
