# At most two tangency feet within 60 degrees

Let three sphere-tangent lines have squared pairwise clearances at least $D=366/625$. If two of their foot angles are at most $60^\circ$, the opposite dot product is strictly below $3/20$. Consequently each foot has at most two neighbors within $60^\circ$. If there are two, the plane through the sphere center and the tangent axis separates them strictly.

## A conditioned three-foot calculation

If the first claim failed, the three edge dots could be relabeled in increasing order, with $e_0\ge3/20$, $e_1,e_2\ge1/2$ and every $e_i\le1-D/2=442/625$. Relabeling all three feet realizes every permutation of edges. The separately concave Gram determinant $G=1+2e_0e_1e_2-\sum_i e_i^2$ is positive on this box by its eight corner values. Reflect space if necessary to make the oriented determinant positive.

Use the oriented tangent frame which points from $p_i$ toward $p_{i+1}$, as in the [three-foot proof](README.md). Represent a tangent line's unoriented bearing by $(x_i,b_i)$ and scale it to the boundary of the unit square with $b_i\ge0$. Three charts suffice. On the first, $b_i=1$ and $-1\le x_i\le1$. On each of the others, $x_i=\pm1$ and $0\le b_i\le1$. Thus even a line along the great circle is present.

For $j=i+1$, $k=i+2$ modulo three, let $e=e_i$, $f=1-e$, $C=e_k-e_i e_j$ and $S=\sqrt G$. Put $Y=x_j C+b_j S$, $V=b_j C-x_j S$, $x=x_i$ and $b=b_i$. In the three-foot proof the two endpoint directions now have components $(x,b,0)$ and $(eY,V,-\sqrt{1-e^2}Y)$. The squared distances from the endpoint feet to the opposite lines, followed by the squared triple-product inequality for the two lines, give

$$
\begin{aligned}
(2f-D)(b^2+x^2)&\ge(1-e^2)x^2,\\
(2f-D)(Y^2+V^2)&\ge(1-e^2)Y^2,\\
[D-f^2](bY-xV)^2+D(1-e^2)x^2Y^2 &\le 2f(2f-D)bxYV.
\end{aligned}
$$

The last inequality follows by expansion or by homogenizing the three-foot formula separately in the two endpoint bearings. It holds also at $b=0$, and remains necessary for parallel lines. Every vertex and bearing uses closed domains. The [integer interval checker](check_two_neighbors.cpp) covers all 27 chart triples. It rejects all 466,049 visited boxes or their descendants, reaching depth 43.

## Two intervals of possible bearings

At a foot $p$ with line direction $u$, suppose two neighboring feet $q,r$ have incident dots $t=p\cdot q,\ v=p\cdot r\ge1/2$. The opposite dot $z=q\cdot r$ is below $3/20$. The angle $A$ between their tangent-plane bearings satisfies

$$
\cos A=\frac{z-tv}{\sqrt{(1-t^2)(1-v^2)}}<\frac{3/20-1/4}{1-1/4}=-\frac{2}{15}.
$$

Indeed replacing $z$ by $3/20$ increases the expression. Its derivative in $t$ then has the sign of $(3/20)t-v<0$, and likewise for $v$.

For a single neighbor with incident dot $t$, let $\theta$ measure its tangent-plane bearing from $u$. The squared distance from this foot to the line $(p,u)$ is $2(1-t)-(1-t^2)\cos^2\theta\ge D$. Thus

$$
\cos^2\theta\le\frac{2}{1+t}-\frac{D}{1-t^2}
\le\frac{1-D}{3/4}=\frac{1036}{1875}.
$$

The right side of the first inequality decreases for $1/2\le t<1$. These bearings lie in two closed arcs centered on the two perpendiculars to $u$. Each arc has aperture $W=2\arcsin\sqrt{1036/1875}$ with $\cos W=-197/1875>-2/15$. Two neighbors therefore cannot lie in the same arc. There are at most two, and their perpendicular components have opposite signs whenever both occur. The graph of the foot pairs within $60^\circ$ is a union of paths, cycles and isolated vertices.

```sh
python3 check_neighbor_constants.py
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_two_neighbors.cpp -o /tmp/cylinder-two-neighbors
/tmp/cylinder-two-neighbors
```
