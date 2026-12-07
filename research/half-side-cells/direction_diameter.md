# Direction diameters forced by cap occupancy

Let $s_k$ be $1/40,1/8,2/7,1/2$ for $k=6,7,8,9$, respectively. In any nine-axis packing at clearance $7653/10000$, every choice of $k$ axes contains directions whose unoriented angle strictly exceeds
\[
D_k=2\arcsin\!\left(\frac{\sqrt3\,s_k}{2\sqrt{1+s_k^2}}\right).
\]
In particular some two directions differ by more than $45.5^\circ$. This applies to every multiplicity partition.

The [direction-cap occupancy theorem](../direction-caps/README.md) rules out $k$ axes inside a projective cap of radius $\arctan s_k$. Suppose instead that every pair in a $k$-set has projective angle at most $D_k$. Since $D_k<60^\circ$, give each direction the orientation within $D_k$ of the first. Oriented pair angles are then at most $2D_k<180^\circ-D_k$, so they all lie in $[0,D_k]$.

Consider a smallest spherical cap containing these oriented points. Its radius $R$ satisfies $R\le D_k<90^\circ$. If $R=0$ the forbidden cap already contains them. For $R>0$, project the boundary points onto the tangent plane at the cap center and normalize the projections. Their convex hull contains the origin. Otherwise a tangent displacement of the center toward a vector with positive dot product against every projected boundary point would strictly shorten all maximal distances. By planar Carathéodory, two or three projected points suffice. If two suffice, they are antipodal. Otherwise the three cyclic azimuth gaps are at most $180^\circ$ and sum to $360^\circ$, hence one is at least $120^\circ$. In either case the corresponding boundary chord has length at least $\sqrt3\sin R$. All chords have length at most $2\sin(D_k/2)$, giving $R\le\arctan s_k$, in contradiction with the occupancy theorem.

Write $K_{ij}=-16\log_2\tan^2(a_{ij}/2)$ for oriented side angle $a_{ij}$. Its absolute value is $-16\log_2\tan^2(\delta_{ij}/2)$ for the projective angle $\delta_{ij}$. Since $\tan^2(D_k/2)=3s_k^2/(4+s_k^2)$, a necessary linear disjunction is that some pair has
\[
|K_{ij}|<\left\lceil-16\log_2\left(\frac{3s_k^2}{4+s_k^2}\right)\right\rceil .
\]
The integer thresholds follow from powers of rational numbers. Parallel group sizes supply the multiplicities in each subset.
