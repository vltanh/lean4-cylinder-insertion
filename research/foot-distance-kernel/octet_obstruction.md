# An octet counterexample and degree-32 moment obstruction

Eight tangent axes have all 28 clearances greater than $0.76549>\sqrt{2-\sqrt2}$ and normalized squared moment $1.1021<S_8<1.1022$ for the [degree-three kernel](octet_kernel.md). The [integer quaternions](octet-obstruction.json) therefore disprove the proposed uniform inequality $S_8<1$. The deletion identity for a putative nine-axis packing still holds.

More generally, consider any positive scalar pair kernel formed from the repository's symmetrized rotation blocks of degrees at most 32. Write $F$ for the kernel and $T=F(I)>0$. There is an octet of clearance at least $0.766$ for which
$$
8+\frac{2}{T}\sum_{i<j} F(g_i^{-1}g_j)>1 .
$$
The same six rational octets work as a set of candidates for every such kernel. All 168 of their pair clearances lie above the insertion threshold.

To prove this, choose an octet with probability proportional to its [positive integer weight](degree32-octets.json), then choose a uniform edge. The [exact moment checker](check_frame_moments.py) verifies positive definiteness, with margin exceeding $10^{-7}$, of each of the 63 symmetrized blocks of the nine-axis edge measure. Thus averaging any nonzero positive kernel over this distribution gives $\mathbb E F(g_i^{-1}g_j)>-T/8$. The mean squared moment on an octet equals $8+56\mathbb E F/T>1$. Some octet in the support realizes at least this mean. Uniform deletion of further vertices preserves the edge distribution, giving consistent marginals through eight axes. No joint distribution on nine compatible axes is asserted.

Run from this directory with Python assertions enabled.

~~~sh
python3 check_octet_obstruction.py
python3 check_frame_moments.py degree32-octets.json
~~~

## Excluding every ninth line near the controls

All six degree-32 octets stay unextendible at $0.7653$ if the eight frames rotate independently by angles at most $1/5000$ radians. The degree-three control stays unextendible even at $3/4$ under the same perturbations.

For each stored homogeneous quaternion $p$, allow an independent perturbation of every coordinate by at most $\|p\|_\infty/5000$. This covers frame rotations through $1/5000$ radians since the unit quaternion displacement is at most half the rotation angle and $\|p\|_2\le2\|p\|_\infty$. Cover the unknown ninth pose by four charts with any maximal absolute coordinate scaled to $1$ and the rest in $[-1,1]$. Every coordinate of its relative quaternion $r=\bar p q=(w,x,y,z)$ is linear in the chart entries. The uncertainty in $p$ adds at most $4\|p\|_\infty/5000$ to each interval radius. Write $D$ for the squared trial clearance. Both inequalities
$$
4x^2z^2\ge D(w^2+z^2)(x^2+y^2),\qquad
(4-D)(x^2+z^2)\ge D(w^2+y^2)
$$
are necessary. The first is the skew distance condition after clearing denominators and remains necessary for parallel lines. The second follows from the distance between their tangency feet. The [integer verifier](check_octet_extensions.py) bisects the three chart coordinates in cyclic order and excludes a box only when one of these inequalities fails strictly on its full interval.

~~~sh
python3 check_octet_extensions.py
~~~
