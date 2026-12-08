# Coupling the sine and half-angle of a spherical side

For each pair of oriented direction vectors, the [determinant constraints](../direction-area/sine_metric.md) use the variable $L=-16\log_2\sin c$, where $c\in(0,\pi)$ is their common spherical side length. The [half-side constraints](../half-side-cells/README.md) use $H=-16\log_2\tan^2(c/2)$ for the same pair. The two measurements obey

$$L=F(|H|),\qquad F(x)=x/2-16+16\log_2(1+2^{-x/16}).$$

This follows from $1/\sin c=(t+t^{-1})/2$ with $t=\tan(c/2)$. The even extension $F(|H|)=16\log_2((2^{H/32}+2^{-H/32})/2)$ is convex. At $H=16k$ its derivative is $(2^k-1)/(2(2^k+1))$. Its supporting lines at $H=\pm16k$ give global lower bounds. The correction $16\log_2(1+2^{-x/16})$ decreases on $x\ge0$, giving an upper bound on every interval $x\ge16k$, including $k=0$.

The [constraint generator](joined_sides.py) lowers the tangent intercepts and rounds the upper corrections upward. It obtains both integer bounds on $16\log_2(1+2^{-k})$ by comparing rational powers of $(2^k+1)/2^k$ with integer powers of two. All resulting inequalities use rational linear arithmetic.

The `joined-bands` profile also divides $0\le |H|\le128$ at $16,32,48,64,96$. On each closed interval the chord through the upper enclosures of $F$ at its endpoints lies above $F$, by convexity. The bounds on the correction in this profile are multiples of $1/8$, certified by raising the same rational to the power $128$.

## The polar triangle determinant

The `polar-volume` profile adds one equality per triangle to `joined-sides`. For three unit directions $u,v,w$, put $d=|\det(u,v,w)|$, and let $a,b,c$ be the lengths of the opposite sides of their spherical triangle. The cyclic unit edge normals are the normalizations of $v\times w,w\times u,u\times v$. The determinant of the unnormalized normals is $d^2$ by the cofactor identity. Their squared determinant after normalization is therefore

$$\frac{d^4}{(\sin a\sin b\sin c)^2}.$$

Write $A,B,C$ for the triangle's interior angles and $E=(A+B+C-\pi)/2$. Dot products of adjacent cyclic edge normals are the negatives of the corresponding angle cosines. Expanding the Gram determinant of the three normals and factoring it with the cosine addition formulas gives

$$1-\cos^2 A-\cos^2 B-\cos^2 C-2\cos A\cos B\cos C
=4\sin E\sin(A-E)\sin(B-E)\sin(C-E).$$

This equals the squared determinant above. Applying $-16\log_2$ gives $4D+32=2(L_{uv}+L_{uw}+L_{vw})+Q_0+Q_1+Q_2+Q_3$, where $D=-16\log_2 d$ and the four $Q$ values are the existing half-excess sine logs. The generic-direction reduction makes every logarithm finite.

## Side lengths in degrees

The `side-length-bands` profile couples $H$ to the [spherical side and angle comparisons](../two-doublet-coverage/side_order.py). Let $c$ be the side in degrees and $x=|90-c|$. The sign of $H$ determines which side of $90^\circ$ contains $c$. The half-angle identity gives

$$|H|=G(x)=16\log_2\!\left(\frac{1+\sin(\pi x/180)}{1-\sin(\pi x/180)}\right),\qquad
G'(x)=\frac{32\pi}{180\ln(2)\cos(\pi x/180)}.$$

The derivative increases on $[0,90)$, so each tangent is a global lower bound and each chord is an upper bound on its own interval. The [generator](side_length_bands.py) encloses $G$ at $0,20,40,60,75,85$ degrees on a grid of quarter units by comparing rational powers with powers of two. It bounds the derivative with the existing [rational sine enclosure](../reflected-doublet-cells/split_graph.py) and the series $\ln 2=2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)$, bounding the tail by a geometric series. If the derivative lies in $[l,u]$, using its midpoint as the slope changes the tangent over this domain by at most $90(u-l)/2$. Subtracting that amount preserves a lower bound on the whole domain.

## Replacing singletons to form four parallel pairs

The `four-pair-replacement` profile combines the strict spherical triangle inequalities with the [safe cap intervals](../wide-doublet-cells/safe_caps.py) and the existing [simultaneous singleton replacement](../terminal-doublet-cells/README.md) on each set of five groups. In particular, six groups with three parallel pairs can retain the three pairs and two singletons. If one retained singleton can be placed at two azimuths separated by $45^\circ$ while the seven other retained axes stay fixed, the replacements give the excluded nine-axis partition $(2,2,2,2,1)$. The same checker allows simultaneous replacements when fewer pairs are retained. It applies the original $0.001^\circ$ slack allowance under generic perturbation.

## Nested straddling pairs

The `nested-sides` profile applies the [nested-pivot bounds](../two-pair-refinement/nested_pivots.py) to the joined side and half-angle model after width normalization. When a pivot straddles a second pair and a third group, the crossing signs between those last two groups can force a ratio below $4845/10000$ between the sines of two inclinations. This separates their scaled sine logs by more than $167/10$. The nested-pivot checker also constrains the corresponding opposite spherical angles.

## Opposite chord products of four directions

The `chord-areas` profile reorients each generic quartet of unit directions $v_0,v_1,v_2,v_3$ using the signs of the alternating complementary determinants. The resulting four vectors have a positive dependence with coefficients $d_i=|\det(v_j,v_k,v_l)|$, where $\{j,k,l\}$ omits $i$. The affine determinant $|\det(v_1-v_0,v_2-v_0,v_3-v_0)|$ is therefore $\sum_i d_i$. Write $c_{ij}=\|v_i-v_j\|$.

The three numbers $A=c_{01}c_{23}$, $B=c_{02}c_{13}$, and $C=c_{03}c_{12}$ are sides of a Euclidean triangle of area $K=\sum_i d_i$. To see this, set $y_j=(v_j-v_0)/c_{0j}^2$ for $j=1,2,3$. The $y_j$ lie in the plane $v_0\cdot y=-1/2$, and $\|y_j-y_k\|=c_{jk}/(c_{0j}c_{0k})$. Scaling this triangle by $P=c_{01}c_{02}c_{03}$ gives sides $A,B,C$. Its original area is $|\det(y_1,y_2,y_3)|$ because its plane is half a unit from the origin. Multiplication by $P^2$ yields the absolute affine determinant claimed above.

Any two of $A,B,C$ give $K\le AB/2$ after relabeling. Also $K\le (\sqrt3/4)(ABC)^{2/3}$. Indeed, if $R$ is the circumradius, the sine law and concavity of sine on $[0,\pi]$ give $ABC/(8R^3)=\prod\sin(\alpha)\le(\sqrt3/2)^3$, and $K=ABC/(4R)$. For any subset of $k$ complementary determinants the arithmetic-geometric mean inequality gives $K\ge k(\prod d_i)^{1/k}$.

Set $D_i=-16\log_2 d_i$ and $E_{ij}=32-64\log_2 c_{ij}$. In the archive's original orientations $E_{ij}=2L_{ij}+H_{ij}$ when $i,j$ have the same reorientation sign, and $2L_{ij}-H_{ij}$ otherwise. Let $P_A,P_B,P_C$ be the sums of the two $E$ values for each opposite-edge product. The [generator](chord_areas.py) applies the two inequalities to every nonempty subset $I$ of the four $D_i$, with $k=|I|$.

$$
4\sum_{i\in I}D_i\ \ge\ k\bigl(P_A+P_B-64+64\log_2 k\bigr),\qquad
6\sum_{i\in I}D_i\ \ge\ k\bigl(P_A+P_B+P_C-192+96\log_2(4k/\sqrt3)\bigr).
$$

Integer powers give lower bounds for the constant terms in the solver.

## Closest tangency feet and wide pairs

The `closest-centered` check combines the spherical triangle half-angle equations with [side comparisons](../two-doublet-coverage/side_order.py), the [closest-foot bound](../foot-distance-kernel/README.md) and [centering of wide parallel pairs](../reflected-doublet-cells/README.md). It uses the existence of a pair of feet with dot product above 0.54 in the full nine-axis configuration.
