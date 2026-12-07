# Spherical direction area with normalized parallel pairs

Measure spherical area in degrees of spherical excess. Choose a common open hemisphere for the oriented direction groups, using the same orientation for both members of each parallel pair. Let $H$ be the area of their geodesic convex hull. At octagonal clearance, one or two parallel pairs of foot width exactly $45^\circ$ force $H\ge15^\circ$. Three or more force $H\ge22.5^\circ$.

For three such pairs and three singleton directions, let $H_5$ be the smallest hull area obtained by deleting one of the six direction groups. Then $3H+H_5\ge90^\circ$. These bounds hold for every choice of common hemispherical orientations. An unstraddling pair can be [normalized to width $45^\circ$](../straddled-outsiders/outside.md) before applying them. Its two moments retain this angular separation when transported together.

## Contracting the cyclic order

Let the clearance be $d$, put $\alpha=2\arcsin(d/2)$, and transport all nine moments to a point of the direction hull. Order the transported moments around its tangent circle. Write $g_i$ for their successive gaps and $E_i$ for the consistently oriented areas of the fan triangles from the pole to the successive directions. When $H<\alpha$, the [spherical transport identity](proof.md#from-clearance-to-a-polygon-of-directions) gives
\[
g_i+E_i\ge\alpha,\qquad g_i\ge\alpha-H,\qquad
\left|\sum_i E_i\right|\ge9\alpha-360^\circ.
\]
Each triangle lies in the hull. Project that hemisphere gnomonically so its geodesics become straight segments. The signed area is the integral of the polygonal winding number against spherical area measure. Away from the edges, the change in polar angle along a straight segment has magnitude strictly below $180^\circ$. A tour with $q$ edges consequently has absolute winding strictly below $q/2$.

At octagonal clearance $\alpha=45^\circ$. If $H<15^\circ$, all moment gaps are greater than $30^\circ$. The minor $45^\circ$ arc of every normalized pair contains no intervening moment. Each pair therefore supplies a zero direction edge in the polygonal tour. With at least one such pair the reduced tour has at most eight edges and absolute winding at most three. Its signed area has magnitude at most $3H<45^\circ$, a contradiction.

With at least three normalized pairs, suppose $H<22.5^\circ$. All gaps exceed $22.5^\circ$, so the same contraction leaves at most six edges. The absolute winding is at most two, giving signed area at most $2H<45^\circ$.

## Deleting a direction

Take three normalized pairs and three singletons. For $H<30^\circ$, each gap exceeds $15^\circ$. Each pair of equal directions then occurs consecutively in the tour or with exactly one intervening direction. Delete one of two consecutive equal directions. From a portion $A,B,A$, erase the out-and-back path and retain one occurrence of $A$. Both operations preserve the winding number. After each deletion, the circular separation of any remaining repeated direction cannot increase in number of edges. Continuing leaves a tour of at most six distinct directions.

The winding has absolute value at most two. Outside the hull obtained by deleting any one original group, a separating line can isolate at most one vertex of the reduced tour on the side of the test point. There is at most one entrance to that half-plane, so the absolute winding is at most one there, by the [hull winding bound](proof.md#bounding-the-winding-number). Hence the area integral has magnitude at most $H+H_5$. Combining $H+H_5\ge45^\circ$ with $H\ge22.5^\circ$ proves $3H+H_5\ge90^\circ$. For $H\ge30^\circ$ the bound follows from $H_5\ge0$.

## Integer angular replay

At the auxiliary clearance $7653/10000$ one has $\alpha>44.98^\circ$. The same arguments give $H>14.9^\circ$ with a normalized pair and $H>22.4^\circ$ with three. When $H\le29.9^\circ$ all gaps exceed $15.08^\circ$ and $H+H_5>44.82^\circ$. For $H>29.9^\circ$ one has $3H>89.7^\circ$. Thus $3H+H_5>89.6^\circ$ throughout. The [constraint generator](parallel_hull.py) applies these rational bounds to the folded bearing coordinates. It constructs each hull from its directed supporting edges in the determinant word.
