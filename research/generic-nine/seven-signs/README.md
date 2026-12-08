# Every seven-line pair-sign pattern is realizable above octagonal clearance

Every assignment of pair signs on seven labelled lines is realized by seven unit-sphere tangent axes with independent direction triples and clearance greater than $383/500=0.766$. Since $0<2-(383/500)^2<\sqrt 2$, this exceeds the regular-octagon clearance $d_*=\sqrt{2-\sqrt 2}$. In particular, no whole nine-line sign class can be excluded solely because it contains a particular seven-line pair-sign pattern.

## Reduction to 27 configurations

For axes $p_i+\mathbb R u_i$, make $ij$ an edge when $(p_i-p_j)\cdot(u_i\times u_j)<0$. Reversing one direction toggles all incident edges. Let $S$ be the set of odd-degree vertices. It has even size. Reversing the directions at every vertex of $S$ toggles precisely the cut from $S$ to its complement. Each vertex in $S$ has $7-|S|$ incident edges toggled, an odd number. Each vertex outside $S$ has an even number toggled. The resulting graph has all degrees even.

An even-degree graph on seven labelled vertices is determined by its induced edges on the first six. The six edges to the last vertex must correct their degree parities, and the degree of the last vertex is automatically even. There are thus $2^{15}=32,768$ such graphs. Permuting the axes relabels the graph. Replacing every foot $p_i$ by $-p_i$ complements the graph and preserves all distances and direction determinants. The 27 arrangements in the certificate have disjoint orbits under these operations, whose union contains all 32,768 graphs.

## Exact physical verification

The [certificate](seven-witnesses.json) gives a mask and seven integer quaternions for each arrangement. Bit $j(j-1)/2+i$ encodes the negative edge $i<j$, with labels starting at zero. For each quaternion $q$, rotate the reference foot and direction $(e_y,e_z)$ by $q/\|q\|$. The second and third rotation columns are rational perpendicular unit vectors. The squared distance of a skew pair is
$$
\frac{((p_i-p_j)\cdot(u_i\times u_j))^2}{\|u_i\times u_j\|^2}.
$$
The [checker](check_seven.py) verifies the frame equations, all 945 triple determinants, all 567 signed pair comparisons and the full orbit count. The least squared distance over these witnesses is $1947233346796713024/3318061609056466337>(383/500)^2$.

~~~sh
python3 research/generic-nine/seven-signs/check_seven.py
~~~
