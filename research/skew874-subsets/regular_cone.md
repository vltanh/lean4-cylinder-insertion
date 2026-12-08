# An exclusion for nearly regular directions of class 874

Orient the nine axes in the signing of class 874 where the six ordinary vertices have positive edges to every other vertex, and the three exceptional vertices have negative edges to each other. A common reversal of all directions preserves these signs. Negating every tangency foot handles the mirror signing.

Suppose that, in this orientation and after a rotation, there are parameters $0\le c<1$ and $s=\sqrt{1-c^2}$ with reference directions
$$
v_i=(s\cos\phi_i,s\sin\phi_i,c),\qquad
|\phi_i-2\pi i/9|\le1^\circ,\qquad 0\le i<9.
$$
Assume the exceptional vertices occupy three consecutive positions. Cyclic relabeling puts them at $6,7,8$. **There is no packing at the octagonal clearance whenever $\|u_i-v_i\|\le s/1000$ for every direction.** This includes arbitrary tangency feet.

With $u_i=v_i$, the clearance is at most $0.735804$. For zero azimuth error it is at most $0.705307$. When $0<c<1$, the sorted triple determinants of the reference directions are positive. This is determinant word zero in the repository convention. 

For an exact convex nonagon in this signing the exceptional vertices must be consecutive at the target clearance. If no two exceptional vertices are adjacent, the nine boundary signs are positive. If exactly two are adjacent, deleting a vertex of that pair leaves an eight-vertex boundary with all signs positive. On a convex spherical boundary of length $k$ in an open hemisphere, the all-positive boundary clearance is strictly less than $2\sin(\pi/k)$ by the [spherical turning-angle estimate](../../classification/homogeneous/proof.md#convex-directions-and-parallel-limits). This excludes every placement on the strictly convex reference nonagon at the target clearance. The sharper eleven-edge numerical bounds apply to the consecutive placement. At $c=0$ the reference directions are coplanar and their determinant signs vanish. The bound for the designated order continues to hold. The limiting value $c=1$ is included in the coefficient calculation. At that pole all actual directions satisfying the perturbation hypothesis coincide, and nine parallel tangent axes have clearance at most $2\sin(\pi/9)$ by the circle gap bound.

## The signed sum

Put $m_i=p_i\times u_i$, with $p_i$ the unit tangency foot, and let $h_{ij}$ be the normalized projection of $u_j$ onto $u_i^\perp$. For nonparallel axes the signed distance is $m_i\cdot h_{ij}+m_j\cdot h_{ji}$. Assign the following symmetric signed coefficients, with unlisted entries zero.

| Edges | Coefficient |
|---|---:|
| $01,12,23,34,45$ | 5 |
| $06,58$ | 4 |
| $07,57$ | 3 |
| $67,78$ | $-6$ |

The sum of their absolute values is 51. If $D$ is the minimum clearance, multiplying these eleven equations by the coefficients and using $\|m_i\|=1$ gives
$$
51D\ \le\ \sum_i\left\|\sum_j w_{ij}h_{ij}\right\|.
$$

At the reference direction $v_i$, choose the tangent basis $(-\sin\phi_i,\cos\phi_i,0)$ and $(-c\cos\phi_i,-c\sin\phi_i,s)$. For $i<j$, write $t=(\phi_j-\phi_i)/2\in(0,\pi)$. The projected ray at $i$ has coordinates $(a,b)$ and the reverse ray in the basis at $j$ has coordinates $(-a,b)$, where
$$
(a,b)=\frac{(\cos t,c\sin t)}{\sqrt{\cos^2 t+c^2\sin^2 t}}.
$$
Upon reflecting $t$ into the first quadrant, the acute angle differs from $20^\circ\min(j-i,9-j+i)$ by at most the azimuth tolerance. Reflection negates $a$ and preserves $b$.

The checker covers $0\le c\le1$ with 512 closed intervals. In each interval it encloses the ray coordinates using the monotonicity of $(1,z)/\sqrt{1+z^2}$ for $z=c\tan t$ at the acute angle. The trigonometric constants use the alternating series for sine, cosine and Machin's formula for $\pi$. Integer square roots give outward bounds at scale $10^{10}$. Summing the largest norms on each box gives the rational bounds $29975518283/42500000000$ and $187629992149/255000000000$ for the two azimuth tolerances.

## Perturbed directions

Each reference edge in the sum satisfies $\|v_i\times v_j\|\ge s|\sin(\phi_j-\phi_i)|>3s/10$. Indeed, its azimuth difference stays at least $18^\circ$ from a multiple of $180^\circ$, and $\sin18^\circ=(\sqrt5-1)/4>3/10$. Write $\eta=s/1000$. Replacing each reference direction by $u_i$ displaces the cross product by at most $2\eta$. For nonzero vectors $a,b$, $\|a/\|a\|-b/\|b\|\|\le2\|a-b\|/\|b\|$, so the unit common normal moves by at most $1/75$. Each transverse ray is a cross product of its unit common normal with a unit axis direction, and moves by at most $1/75+\eta$. The normalized eleven-edge sum can therefore increase by at most $2(1/75+1/1000)$. Even after that increase the one-degree bound remains below $153/200<\sqrt{2-\sqrt2}$.

Run the standard-library verifier with Python 3.

~~~sh
python3 check_regular_cone.py
~~~
