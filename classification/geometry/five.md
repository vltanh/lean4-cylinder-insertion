# Exclusion of five parallel axes

Use tangent lines to the unit sphere and let $d=2\sin(\pi/8)>153/200$ be the required separation. The five parallel axes can be taken vertical. Their feet lie on the horizontal unit circle at mutual angular distance at least $\pi/4$. A line outside this direction class projects to a planar line $n\cdot x=y$ where $n$ is a horizontal unit normal. The projected line contains the projection of its own foot, hence $|y|\le1$. Clearing the five vertical lines requires $|n\cdot p_j-y|\ge d$ for each of their feet.

## A common frame for all four outsiders

The allowed feet lie in one or both of the arcs $n\cdot p\ge y+d$, $n\cdot p\le y-d$. Classify by occupied arcs. If only one is occupied, choose the sign of $n,y$ to put all five in the latter arc. Its length must be at least $\pi$. Consequently $y\ge d$. The vacant gap around $n$ has length at least $2\arccos(1-d)>3\pi/4$. There is just one such gap: the three remaining gaps would otherwise have total length at least $3\pi/4$. Denote this unique gap's length by $G$; the four remaining gaps show that $G\le\pi$. Set its midpoint azimuth to zero. If $a$ is the azimuth of $n$, the nearer endpoint has projection $\cos(G/2-|a|)\ge\sin|a|$. In particular
$$
y\ge d+\sin|a|,\quad |a|<0.241.
$$

If both arcs are occupied then $|y|\le1-d$. Neither can have four feet: even the longer has half-width at most $\arccos(2d-1)<3\pi/8$. Choose the sign to put two feet toward $n$ and three toward $-n$. The half-widths about $-n,n$ respectively are $A=\arccos(d-y)$ and $B=\arccos(d+y)$. The triple spans at least $\pi/2$ and the pair spans at least $\pi/4$, so $d-\cos(\pi/4)\le y\le\cos(\pi/8)-d$. In particular $0.057<y<0.160$. Concavity of arccosine on $[0,1]$ gives $A+B\le 2\arccos d<\pi/2$. Each inter-group gap exceeds $\pi/2$ by the half-width bound. Each is at most $\pi+A+B-3\pi/4<3\pi/4$ because the clusters must also fit their respective minimum spans. Each intra-triple gap is at most $2A-\pi/4<\pi/2$, since $A<3\pi/8$; the pair gap is at most $2B<\pi/2$. Thus no single-arc outsider can coexist with this case. The two gaps above $\pi/2$ determine the partition uniquely across all outsiders. Take the direction opposite the middle of the triple's short containing arc as azimuth zero. Then
$$
|a|\le A-\pi/4<0.143,\quad y\ge d-\cos(\pi/4+|a|).
$$
The short containing arc here extends between the first and last feet of the triple in the occupied cap.

## The two compact pose domains

Write $n=(\cos a,\sin a,0)$, $h=(-\sin a,\cos a,0)$ and $z=(0,0,1)$. Each outsider admits the frame
$$
u=h\sin b+z\cos b,\qquad
p=n\cos g+(h\cos b-z\sin b)\sin g.
$$
Choose the orientation with $u\cdot h\ge0$, so $0\le b\le\pi$. Here $y=\cos g$. The single-arc domain satisfies $|g|\le \arccos d<0.7$. In the split-arc domain $1.40<|g|<1.515$. The stated decimal enclosures follow, for example, from $3.14<\pi<22/7$, $0.707<\cos(\pi/4)<0.708$, $\cos(\pi/8)<0.925$, $\sin(0.241)>0.235$, $\cos(0.7)<0.765$, $\cos(0.785+0.143)<0.605$, $\cos(1.40)>0.160$, and $\cos(1.515)<0.057$. These scalar trigonometric comparisons also follow directly from the Taylor enclosure used below.

## Exact graph check

Compile and run with a C++17 compiler and GMP.
```sh
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined verify_five.cpp -lgmpxx -lgmp -o verify_five
./verify_five
```

The program covers the stated $a,g$ intervals and $0\le b\le22/7$ by boxes with outward-rounded endpoints. It filters $a,g$ boxes only if the exact upper bound for $\cos g$ lies below the appropriate lower bound in $|a|$. It represents each box by its midpoint tangent frame and uniform Euclidean vector errors $e_p,e_u$. With coordinate radii $r_a,r_g,r_b$, the geometric errors are bounded by $r_a+r_g+r_b|\sin g_0|$ and $r_a+r_b$, respectively. This follows by varying the azimuth, then the tilt at midpoint phase $g_0$, and finally the phase. 

All coordinate computations use integers scaled by $Q=2^{26}$. Trigonometric values at dyadic centers with magnitude at most 4 are evaluated by degree-32 Taylor polynomials using GMP rational arithmetic. The truncation error is bounded by $4^{33}/33!<1/Q$. Rounding to the integer scale gives total component error below $2/Q$. A truncated product of two trigonometric components has error at most $6/Q$, and a three-factor product at most $10/Q$. Thus each final foot and direction has Euclidean midpoint error smaller than $32/Q$. Cells are internally incompatible, verified by $2e_p<153/200$.

For each pair of cells the checker proposes line parameters using floating point. Every decisive test rounds the two parameters to multiples of $2^{-16}$ and verifies by integer arithmetic
$$
\|p_i+s u_i-p_j-t u_j\| < 153/200-e_{p_i}-e_{p_j}-|s|e_{u_i}-|t|e_{u_j}.
$$
It removes an edge only when the inequality is strict with a positive right-hand side. The left-hand vectors in this test use the scaled approximate midpoints. Scaled trigonometric products fit in signed 64 bits. With $|s|,|t|\le64$, the final three scaled displacement coordinates have absolute values below $2^{51}$ and their squared norm fits in signed 128 bits.

After enumerating all increasing quadruples via bitset intersection, the exact output is
```text
single cells 2870 edges 247456 triangles 328236 four-cliques 0
split cells 1680 edges 299776 triangles 0 four-cliques 0
```
Four simultaneous outsiders would require a four-clique. This contradiction rules out a direction class of exactly five. It applies regardless of coincidences among the directions of the other four lines. The previously established exclusion of multiplicities at least six then gives maximum multiplicity four.
