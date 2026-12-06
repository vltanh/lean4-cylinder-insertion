# A negative reaction must sometimes face an obtuse foot

Let a positive contact support on distinct tangent axes have common clearance $R\ge2\sin(\pi/8)$, and suppose the active normals span three dimensions. Write its radial force and moment identities as
$$\sum_i f_i p_i=0,\quad Q=\sum_i f_i p_i p_i^T\succ0.$$
If the number $m$ of strictly negative reactions lies between one and three inclusive, at least one positive-reaction foot makes a strictly obtuse angle with a negative-reaction foot.

For a contradiction suppose all such cross dot products are nonnegative. Put $h=R^2/2$. If $p_i,p_j$ are distinct feet, their chord is at least the distance between their lines, so $p_i\cdot p_j\le 1-h$. Write $a_j=-f_j>0$ at negative vertices and $A=\sum a_j$. For a negative vertex $k$, put $c_i=p_i\cdot p_k$ at positive vertices and $t_{jk}=p_j\cdot p_k$ at other negative vertices. Subtraction of the force identity evaluated at $p_k$ from $p_k^TQp_k>0$ yields
$$ \sum_{f_i>0} f_i c_i(1-c_i) < \sum_{j\ne k, f_j<0} a_j t_{jk}(1-t_{jk}). $$
Use $0\le c_i\le1-h$ and the force identity once more. Then
$$
 h a_k < \sum_{j\ne k,f_j<0} a_j t_{jk}(1-h-t_{jk})
 \le \tfrac14(1-h)^2\sum_{j\ne k} a_j .
$$
Summing in $k$ gives $h<(m-1)(1-h)^2/4$. In the insertion interval $1-1/\sqrt2\le h<1/2$. The left side is larger than $1/4$, while the right side is at most $2(1/\sqrt2)^2/4=1/4$. This contradiction proves the assertion.

The insertion-interval upper bound on $h$ is optional. Where any such acute cross pair exists, the chord bound itself requires $h\le1$, and the same contradiction then applies throughout the larger interval $1-1/\sqrt2\le h\le1$.

By the lifted affine work identity the four-dimensional moment matrix of $(p_i,1)$ is positive definite. It needs at least four positive summands. Thus on any support with at most seven active vertices and at least one negative reaction, the obtuse pair is necessary.
