# Shared angles for five and six directions

A direction can belong to several of the [four-face tetrahedra](../cyclic-doublets/README.md). Keeping its edge rays and all its tangency feet at the same azimuths in every tetrahedron rules out additional sign patterns. The verifier takes a grouped shape, its determinant word, and a box budget. It returns success only after exhausting the interval cover. The [three-pair archive](../foot-triangle-cells/cap-certificates.json) gives the inputs used to close whole primary classes.

Let $u_i$ be the oriented unit directions and $n_{ij}=(u_i\times u_j)/\|u_i\times u_j\|$. Place a reference ray $n_{ir}$ at azimuth zero in $u_i^\perp$, with positive sense around $u_i$. Fold every other ray $n_{ij}$ into the first semicircle by negating it exactly when $\det(u_i,u_r,u_j)<0$. Its true azimuth is its folded angle plus $180^\circ$ times this sign bit. For two folded rays, the sign of $\det(u_i,u_j,u_k)$ changes by both folding bits. The positive sign places folded $j$ before folded $k$. A physical generic star therefore gives a strict total order. The checker computes each rank by counting its predecessors.

For a four-element subset in its original group order, let $c_j$ be the sign of the direction cofactor, the determinant omitting group $j$ multiplied by $(-1)^j$, indexing the subset from zero. Reorienting the four directions by their cofactors yields a positive dependence. The oriented boundary ray in face $i$ on its edge with face $j$ is $c_i c_j n_{ij}$. The interior angle opposite that edge is the supplement of the angle between the other two boundary rays. It is either the difference between their folded bearings or its supplement. The original folding signs and the cofactors determine which. Thus one set of folded angles supplies the face angles of every four-subset.

On each tetrahedron, the angles incident to a vertex obey the three side inequalities of a spherical triangle and have sum at most $360^\circ$. The products of forward and reverse face sines agree around each simple cycle of faces by the common-edge sine rule. The verifier propagates these restrictions back to the shared ray azimuths.

For a foot of phase $a$ the projection on a ray of azimuth $r$ is $\cos(a-r)$. The signed projections at opposite ends of an edge must sum to at least $7653/10000$. If both feet of the opposite group carry the same sign, the smaller favorable projection is at most $\cos(w/2)$ for a pair of minor width at least $w$, because their mean foot has norm at most $\cos(w/2)$. Each inequality therefore bounds a cosine from below. All possible angular translates satisfying this bound are retained.

When a reference ray comes from a pair straddling the current group, its projection has absolute value at most $1-d_0$, where $d_0=7653/10000$. Two feet cannot occupy the same one of the two resulting arcs, since each arc has width less than $28^\circ$ and every retained pair has width at least $45^\circ$. If the group straddles another group, the outgoing favorable projection at either endpoint is at least $2d_0-1$. Since $2d_0-1>1-d_0$, the outgoing bit and the side of that ray determine the incoming arc of the first foot. Otherwise the checker branches over both choices.

All interval endpoints, circular bounds and cycle products use the same integer enclosures as the four-face checker. Stars with zero folded gaps and their limiting angles are included in the closed boxes. For applications in the catalogue, the direction word is obtained after arbitrarily small rigid rotations of the groups, preserving their widths and keeping all cross-group distances above the auxiliary clearance. The checker returns failure if it exhausts its box budget or reaches the angular grid with a surviving box.

```sh
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all research/coupled-direction-cells/check.cpp -o /tmp/cylinder-coupled
/tmp/cylinder-coupled 011333-000000012230011 63664 15000
```
