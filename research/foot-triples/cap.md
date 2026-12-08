# A cap containing at most two tangency feet

**Theorem.** If three unit-sphere tangent lines have pairwise squared distances at least $D=366/625$, there is no unit vector $n$ with $n\cdot p_i\ge H=19/25$ at all three tangency feet. Thus the least spherical cap containing the three feet has radius strictly greater than $\arccos(19/25)$. In particular a closed cap of height $7653/10000$ contains at most two feet in any configuration at the insertion clearance.

A [rational quaternion example](check_cap_control.py) has pair clearances strictly above $765367/1000000>\sqrt{2-\sqrt2}$, yet its three feet lie in a cap of height greater than $7588693/10000000$. The best universal radius lower bound at the octagonal clearance therefore lies between $\arccos(19/25)$ and $\arccos(7588693/10000000)$, an interval of approximately $0.100^\circ$.

## A rational test for the cap

Suppose the common pole exists. Give the feet cyclic names $p_0,p_1,p_2$ and write $x=p_0\cdot p_1$, $y=p_1\cdot p_2$, $z=p_2\cdot p_0$. By the spherical triangle inequality each dot is at least $2H^2-1=97/625$. Each is at most $1-D/2=442/625$, since the chord between the feet joins a point of each line. Relabel so that $x\le y\le z$. All six permutations of the three edges come from permutations of the feet. On the resulting box the Gram determinant
$$
G=1+2xyz-x^2-y^2-z^2
$$
is strictly positive. The polynomial is concave in each variable separately and its least value at the eight corners of the unsorted cube is $31955616/244140625$. Reflect space as necessary to make the determinant of the three foot vectors positive.

For any nonnegative $u,v,w$ of sum $1000$, the vector $m=(up_0+vp_1+wp_2)/1000$ must satisfy $\lVert m\rVert\ge n\cdot m\ge H$. Hence the norm-square inequality
$$
u^2+v^2+w^2+2(uvx+vwy+wuz)\ge 1000^2 H^2
$$
is necessary for every such weight triple. In an interval box the checker uses the upper endpoints of $x,y,z$ on the left. Whenever the resulting upper bound is strictly below the right side, it excludes the entire box.

The row sums of the adjugate of the trial Gram matrix propose weights. At its upper-end dots $x',y',z'$ those row sums are $(1-y')(1+y'-z'-x')$, $(1-z')(1+z'-x'-y')$, and $(1-x')(1+x'-y'-z')$. If all are positive, normalize, round the first two to integers, and take the third as the remainder. The checker verifies nonnegativity and the displayed strict integer test. Otherwise it proceeds with the line-clearance tests and subdivision. This uses only a necessary convex-combination inequality. It applies whether the least containing cap is determined by two or three feet.

## All tangent-line bearings

At $p_i$ use the oriented tangent frame directed first toward $p_{i+1}$, with cyclic indices. Each nonzero unoriented tangent direction can be written either $(t_i,1)$ or $(1,t_i)$ with $-1\le t_i\le1$, by dividing by its component of largest absolute value. This includes both boundary bearings and directions along a great circle. The eight choices for the three charts exhaust all bearings.

Write the local coordinates as $(a_i,b_i)$. On edge $i$ let $j=i+1$, $k=i+2$, $e=e_i$, $C=e_k-e_ie_j$, $S=\sqrt G$ and $f=1-e$, with $(e_0,e_1,e_2)=(x,y,z)$. In the endpoint's frame along the returning edge put $Y=a_j C+b_j S$ and $V=b_j C-a_j S$. All pair sines are nonzero on the dot box, so this transformation omits only a positive scale factor. The two point-to-line distance tests and the line-to-line scalar-triple-product test from the [three-foot calculation](README.md) become
$$
\begin{aligned}
(2f-D)(a_i^2+b_i^2)&\ge(1-e^2)a_i^2,\\
(2f-D)(Y^2+V^2)&\ge(1-e^2)Y^2,\\
(D-f^2)(b_iY-a_iV)^2+D(1-e^2)a_i^2Y^2&\le 2f(2f-D)b_i a_iYV .
\end{aligned}
$$
The last comparison still holds when the directions are parallel, because the squared cross product then vanishes. The [checker](check_cap.cpp) uses outward-rounded integer intervals for these three inequalities and splits closed boxes. The replay excludes all 22,591,466 visited boxes or their descendants and reaches depth 61.

## A polynomial consequence for every foot triple

For the dots $x,y,z$ of any three compatible feet, set
$$
L=3-2(x+y+z)+2(xy+yz+zx)-x^2-y^2-z^2.
$$
Then the cap theorem gives the strict inequality
$$
1+2xyz-x^2-y^2-z^2 < \left(\frac{19}{25}\right)^2 L .
$$
In fact $L=\lVert(p_1-p_0)\times(p_2-p_0)\rVert^2>0$. The three distinct sphere points cannot be collinear. A unit normal to their affine plane, with its sign chosen toward the plane, has the same dot $\sqrt{G/L}$ with all three feet. Here $G$ is the square of their scalar triple product. A dot of $19/25$ or greater would yield the forbidden cap. This inequality holds for arbitrary signs of the pair dots, including when the affine plane passes through the origin.

## A planar graph at a wider angle

Join two of nine feet when their dot product is at least $2H^2-1=97/625$. For an edge $p,q$, its spherical midpoint $m=(p+q)/\lVert p+q\rVert$ satisfies $m\cdot p=m\cdot q=\sqrt{(1+p\cdot q)/2}\ge H$. Every other foot has dot strictly below $H$ with $m$ by the cap theorem. The linear functional $m\cdot x$ therefore exposes the segment $pq$ in the convex hull of the feet. All joined pairs belong to the planar hull graph, which has at most $3\cdot9-6=21$ edges. Thus at least 15 of the 36 pair angles strictly exceed $2\arccos(19/25)>81^\circ$.

Run from this directory.

```sh
python3 check_cap_control.py
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_cap.cpp -o /tmp/cylinder-foot-cap
/tmp/cylinder-foot-cap
```
