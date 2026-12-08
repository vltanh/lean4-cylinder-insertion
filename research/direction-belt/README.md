# Every plane misses an axis direction by more than five degrees

Suppose nine lines tangent to the unit sphere have pairwise distances at least $a=7653/10000$. For every plane through the origin, at least one unoriented line direction makes an angle greater than $5^\circ$ with that plane. This includes parallel direction groups and equality of line clearances. Equivalently, the centrally symmetric convex hull of the eighteen oriented unit directions contains the ball of radius $\sin 5^\circ$ in its interior.

## Flatten the tangency feet

Choose a plane with unit normal $z$. Write each oriented unit direction and its unit tangency foot as
$$
 u_i=\cos e_i\, w_i+\sin e_i\,z,\qquad
 p_i=\cos\psi_i\,v_i+\sin\psi_i\,b_i,\qquad
 v_i=z\times w_i,\quad b_i=\cos e_i\,z-\sin e_i\,w_i ,
$$
with $w_i$ a unit horizontal vector. Reversing the axis negates $v_i$ and keeps $b_i$. Choose the orientation so that $-90^\circ\le\psi_i\le90^\circ$. Suppose every $|e_i|\le5^\circ$.

Consider an ordered pair with positive azimuth difference $0<\Delta<180^\circ$ between the $w_i$. The other sense follows by interchanging the pair. Write $q_i=\tan e_i$, $k_i=\sec e_i$. In the two tangent bases $(v,b)$ the unit common normal has coordinates $(\sin\alpha_i,\cos\alpha_i)$ and $(\sin\alpha_j,\cos\alpha_j)$, with positive second components. Up to a common positive factor the pairs are
$$
 (q_i\cos\Delta-q_j,k_i\sin\Delta),\qquad
 (q_i-q_j\cos\Delta,k_j\sin\Delta).
$$
Indeed, $u_i\times u_j$ divided by $\cos e_i\cos e_j$ is $\sin\Delta\,z+q_i v_j-q_j v_i$.

Put $A=(\alpha_i+\alpha_j)/2$ and $B=(\alpha_i-\alpha_j)/2$. Adding or subtracting the first components and dividing by the sum of the second gives
$$
 \tan A=\frac{q_i-q_j}{k_i+k_j}\cot(\Delta/2),\qquad
 \tan B=-\frac{q_i+q_j}{k_i+k_j}\tan(\Delta/2).
$$
Both coefficients have magnitude at most $\sin5^\circ$, since $|q_i|=k_i|\sin e_i|$. The pair clearance equals
$$
 2\left|\cos\left(\frac{\psi_i+\psi_j}{2}+A\right)
         \sin\left(\frac{\psi_i-\psi_j}{2}+B\right)\right|.
$$
This follows by subtracting $\sin(\psi_j+\alpha_j)$ from $\sin(\psi_i+\alpha_i)$. At $\Delta=0$ the bound with $|A|\le90^\circ$ and $B=0$ is the flattened chord $2\sin(|\psi_i-\psi_j|/2)$. At $\Delta=180^\circ$ the bound with $A=0$ and $|B|\le90^\circ$ gives $2\cos(|\psi_i+\psi_j|/2)$. A parallel pair attains its corresponding chord, and other perpendicular-to-azimuth degeneracies obey the bounds by continuity.

## Nine angles on one circle

Sort the nine $\psi_i$ and first use closed bins of width four degrees. For a pair of phase bins, take $G=\max|\psi_i-\psi_j|/2$ and $S=\min|\psi_i+\psi_j|/2$. For a candidate azimuth-gap bin $[l,h]$ of width one degree, define
$$
 E(t)=\arctan(\sin5^\circ\cot(t/2)),\quad E(0)=90^\circ,\quad E(180^\circ)=0.
$$
The product formula bounds the distance above by
$$
 2\cos\big(\max(0,S-E(l))\big)
   \sin\big(\min(90^\circ,G+E(180^\circ-h))\big).
$$
The checker keeps every azimuth-gap interval whose outward-rounded upper bound reaches $a$.

For three azimuths on a circle, the three minor gaps sum to $360^\circ$ or one equals the sum of the other two. For four azimuths, one of their three undirected Hamiltonian cycles has minor gaps summing to at most $360^\circ$: traverse the circle in cyclic order. The checker applies both tests to every triple and quadruple of the proposed phase bins. It enumerates the sorted bins with repetition and subdivides each surviving full tuple into one-degree bins. Every feasible configuration supplies such a tuple at both resolutions. On the four-degree grid there are 2,604,101 prefix nodes and 439 surviving complete tuples. Refinement visits 79,323 further prefixes and leaves no complete tuple.

Sine and cosine bounds use alternating Taylor polynomials with rational endpoints. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ supplies rational bounds on $\pi$. The generator rounds each $E(t)$ upward to a multiple of $1/16$ degree and sine values upward in units of $10^{-8}$. The final product comparison uses 128-bit integers. From this directory run

~~~sh
python3 belt_constants.py 5 > /tmp/cylinder-belt-5-table
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_belt.cpp -o /tmp/cylinder-belt-5
/tmp/cylinder-belt-5 < /tmp/cylinder-belt-5-table
~~~
