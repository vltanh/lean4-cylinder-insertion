# Shared-normal exclusions for three determinant orders

At clearance $153/200$, no generic packing in class 70 can have the determinant word of its archived conic representative. Its certificate combines 49 elementary inequalities with a common distribution on normal signs. The same calculation applies to two archived integer orders. Each exclusion holds for every choice of directions with that determinant word.

| Class | Archived order | Simultaneous sign lists | Integer multipliers |
|---|---|---:|---:|
| 70 | Conic | 823 | 49 |
| 334 | Integer | 714 | 40 |
| 761 | Integer | 887 | 38 |

For each pair $i<j$ write $n_{ij}=(u_i\times u_j)/|u_i\times u_j|$. If $w$ is uniform on the unit sphere, the probability that $w\cdot n$ and $w\cdot m$ have opposite signs is the angle between $n$ and $m$ divided by $180^\circ$. Indeed, in the plane spanned by $n,m$, the azimuth of the projected $w$ is uniform. This formula also holds at angles zero and $180^\circ$.

Consider a single draw of $w$ for all 36 normals. At any axis, project $w$ onto its transverse plane. Its positive scalar products occur in an open semicircle. In the determinant word's folded order of the eight incident normals there are eight possible positions at which the sign changes, together with their simultaneous reversals. Signs on an edge must agree between its two endpoints when expressed using the same $n_{ij}$. Enumerating these local lists and matching the shared signs gives the number of sign lists in the table, modulo simultaneous reversal. Retaining every locally consistent list suffices even if some cannot occur. Zero scalar products have probability zero.

Let $m_t$ be 180 times the probability of list $t$. The nonnegative masses sum to 180. Each folded coordinate $z_{ik}$ in the angular model is the sum of $m_t$ over exactly those lists where the $k$th folded ray and the first folded ray differ in sign. This constrains all nine transverse planes simultaneously. The same common-normal distribution is used in [PR #4's angular witness](https://github.com/vltanh/lean4-cylinder-insertion/blob/0e2102ea40989e9ce89d14b08e111bbc1d61c83b/research/direction-area/proof.md).

The integer data select two kinds of inequalities. Each **offset** row says that the indicated signed offset, or its negative, is at most its angular distance $a_{ij}$. Each **bearing** row has the form $k a_{ij}+l a_{ji}\le B$. To check its bound, partition each bearing coordinate into intervals of width $1/20$ degree. At the lower endpoints use the rational upper cosine bound through the positive Taylor term of degree 16. Discard a pair of intervals only if these upper bounds sum to less than $153/200$. The upper endpoints of every retained box satisfy the asserted inequality. The existing individual angular bound puts both coordinates in $[0,104]$ degrees.

Multiply the selected inequalities by their positive integer weights and add. Substitute the compact angular formula for each signed offset and move the constant and circular-cut terms to the right. On the left the coefficient of each reference offset $r_i$ contributes at least $-104$ times its absolute value. A bearing coefficient $b$ contributes at least $104\min(b,0)$. For the folded coordinates let $c_t$ be their total coefficient on cut $t$. Their contribution is $\sum_t m_t c_t\ge180\min_t c_t$. These three integer lower bounds give a single necessary linear inequality in the original wrap indicators. For each row in the table, adding the corresponding inequality makes its strict angular system unsatisfiable. The checker recomputes the inequality with integer arithmetic and replays that last decision in rational linear arithmetic.

Run the following with the pinned archive used by the other chamber replays.

```sh
python3 research/generic-nine/chamber-certificate/check_conic70.py /path/to/skew-directions.json
```
